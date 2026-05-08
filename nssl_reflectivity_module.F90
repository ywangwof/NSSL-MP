! NSSL-MP Reflectivity Implementation Template
! This module shows how to implement NSSL-MP reflectivity calculations
! for use in diagnostic initialization or post-processing

module nssl_reflectivity_calculations

    implicit none
    private

    ! Public subroutine
    public :: compute_nssl_reflectivity

    ! Parameters (these should be set from namelist or configuration)
    real, parameter :: PI = 3.14159265358979
    real, parameter :: ZSCALE = 1.0e-18  ! Convert to mm^6/m^3

    ! Dielectric and density constants
    real, parameter :: CR2 = 0.224        ! Dielectric constant factor (Ferrier 1994)
    real, parameter :: KSQ = 0.189        ! For equiv. ice sphere
    real, parameter :: RWD = 1000.0       ! Water density
    real, parameter :: SWDN0 = 100.0      ! Default snow density
    real, parameter :: HWDN1T = 500.0     ! Default graupel density

    ! Number concentration intercept parameters
    real, parameter :: CNOR = 8.0e5       ! Rain
    real, parameter :: CNOS = 3.0e6       ! Snow
    real, parameter :: CNOH = 4.0e5       ! Graupel
    real, parameter :: CNOHL = 4.0e4      ! Hail

    ! Minimum thresholds
    real, parameter :: QRMIN = 1.0e-12
    real, parameter :: QSMIN = 1.0e-12
    real, parameter :: QHMIN = 1.0e-12
    real, parameter :: QHLMIN = 1.0e-12
    real, parameter :: CXMIN = 1.0e-8     ! Number concentration threshold

    ! Size distribution parameters
    real, parameter :: ALPHAR_DEFAULT = 0.0    ! Rain
    real, parameter :: ALPHAS_DEFAULT = 2.0    ! Snow
    real, parameter :: ALPHAH_DEFAULT = 2.0    ! Graupel
    real, parameter :: ALPHAHL_DEFAULT = 0.5   ! Hail
    real, parameter :: RNU = 0.0               ! Rain shape parameter
    real, parameter :: SNU = 0.0               ! Snow shape parameter
    real, parameter :: CINU = 0.0              ! Cloud ice shape parameter

    ! Gamma function approximations (pre-calculated for efficiency)
    real, parameter :: GSNOW1 = 1.0  ! Gamma(SNU+1) - set based on SNU value
    real, parameter :: GSNOW73 = 1.0 ! Gamma(SNU+7/3)

    ! WET GROWTH PARAMETERS
    real, parameter :: QWMIN = 1.0e-12    ! Minimum wet water content
    real, parameter :: XVHMN = 1.0e-12    ! Min volume (graupel)
    real, parameter :: XVHMX = 1.0e-3     ! Max volume (graupel)
    real, parameter :: XVHLMN = 1.0e-12   ! Min volume (hail)
    real, parameter :: XVHLMX = 1.0e-3    ! Max volume (hail)
    real, parameter :: XVSMN = 1.0e-12    ! Min volume (snow)
    real, parameter :: XVSMX = 1.0e-3     ! Max volume (snow)

    ! Additional snow reflectivity constant
    real, parameter :: SNOW_CONST1 = 1.0e18 * 323.3226 * 0.106214**2
    real, parameter :: SNOW_CONST2 = 917.0**2

contains

    !=========================================================================
    ! Main subroutine to compute reflectivity using NSSL-MP formulas
    !=========================================================================
    subroutine compute_nssl_reflectivity( &
            ! Input scalars
            qr, qc, qi, qs, qh, qhl, &
            nr, ni, ns, nh, nhl, &
            rho_air, temp, &
            ! Optional: wet growth and higher moments
            qrw, qsw, qhw, qhlw, &  ! Liquid water fractions
            zr, zs, zh, zhl, &       ! Reflectivity moments (3rd moment)
            vs, vh, vhl, &           ! Volume moments
            ! Flags
            ipconc, idbzci, iusewetsnow, iusewetgraupel, iusewethail, &
            ! Output
            dbz, dbz_rain, dbz_snow, dbz_graupel, dbz_hail, dbz_ice &
            )

        implicit none

        ! Input arguments
        real, intent(in) :: qr, qc, qi, qs, qh, qhl  ! Mixing ratios
        real, intent(in) :: nr, ni, ns, nh, nhl      ! Number concentrations
        real, intent(in) :: rho_air, temp            ! Air density, temperature
        real, intent(in), optional :: qrw, qsw, qhw, qhlw  ! Wet water content
        real, intent(in), optional :: zr, zs, zh, zhl  ! 3rd moments
        real, intent(in), optional :: vs, vh, vhl    ! Volume moments
        integer, intent(in), optional :: ipconc, idbzci, iusewetsnow
        integer, intent(in), optional :: iusewetgraupel, iusewethail

        ! Output arguments
        real, intent(out) :: dbz
        real, intent(out), optional :: dbz_rain, dbz_snow, dbz_graupel, dbz_hail, dbz_ice

        ! Local variables
        real :: dtmp_total
        real :: dtmpr, dtmps, dtmph, dtmphl, dtmpi
        real :: g1, zx, ze
        real :: xcnos, xcnoh, xvs, xvh, swdn, hwdn, hldn
        real :: swdia, hwdia, csh, chw, dads
        real :: qxw, qsw_use, qhw_use, qhlw_use
        real :: vr, csw
        real :: ksq_eff, x
        real :: dnsnow, gtmp
        integer :: ipconc_use, idbzci_use
        logical :: lwetsnow, lwetgraupel, lwethail

        ! Set defaults for optional arguments
        ipconc_use = 5
        if (present(ipconc)) ipconc_use = ipconc

        idbzci_use = 1
        if (present(idbzci)) idbzci_use = idbzci

        lwetsnow = .false.
        if (present(iusewetsnow)) lwetsnow = (iusewetsnow > 0)

        lwetgraupel = .false.
        if (present(iusewetgraupel)) lwetgraupel = (iusewetgraupel > 0)

        lwethail = .false.
        if (present(iusewethail)) lwethail = (iusewethail > 0)

        ! Initialize output
        dtmp_total = 0.0
        dtmpr = 0.0
        dtmps = 0.0
        dtmph = 0.0
        dtmphl = 0.0
        dtmpi = 0.0

        !=====================================================================
        ! RAIN REFLECTIVITY
        !=====================================================================
        if (qr >= QRMIN) then
            if (nr > CXMIN) then
                ! Two-moment rain
                g1 = gamma_ratio(6.0_8 + ALPHAR_DEFAULT, &
                                 3.0_8 + ALPHAR_DEFAULT, &
                                 2.0_8 + ALPHAR_DEFAULT, &
                                 1.0_8 + ALPHAR_DEFAULT)

                zx = g1 * (rho_air * qr)**2 / nr
                ze = 1.0e18 * zx * (6.0 / (PI * 1000.0))**2
                dtmpr = ze
            end if
        end if

        !=====================================================================
        ! SNOW REFLECTIVITY
        !=====================================================================
        if (qs >= QSMIN) then

            if (ns > CXMIN) then
                ! Two-moment snow
                qsw_use = 0.0
                if (present(qsw)) qsw_use = qsw

                ! Estimate effective density if available
                if (present(vs)) then
                    if (vs > 0.0) then
                        swdn = rho_air * qs / vs
                        swdn = max(100.0_8, min(300.0_8, swdn))
                    else
                        swdn = SWDN0
                    end if
                else
                    swdn = SWDN0
                end if

                if (lwetsnow .and. qsw_use > QWMIN) then
                    ! Wet snow case
                    dtmps = 3.6e18 * (SNU + 2.0) * &
                            (0.224 * (qs + qsw_use) + 0.776 * qsw_use) * &
                            (qs + qsw_use) / &
                            (ns * (SNU + 1.0) * RWD**2) * rho_air**2
                else
                    ! Dry snow case - using Cox mass relationship
                    ksq_eff = 0.189
                    dnsnow = 0.0346159 * sqrt(ns / (qs * rho_air + 1.0e-30))

                    if (dnsnow < 900.0) then
                        dtmps = SNOW_CONST1 * &
                                (ksq_eff * qs + (1.0 - ksq_eff) * qsw_use) * &
                                qs * rho_air**2 * GSNOW73 / &
                                (ns * SNOW_CONST2 * GSNOW1 * &
                                 (1.0 + SNU)**(4.0/3.0))
                    else
                        ! Ice sphere approximation for very dense snow
                        dtmps = (36.0 / PI**2) * 1.0e18 * (SNU + 2.0) * &
                                (0.224 * (qs + qsw_use) + 0.776 * qsw_use) * &
                                (qs + qsw_use) / &
                                (ns * (SNU + 1.0) * RWD**2) * rho_air**2
                    end if
                end if
            end if
        end if

        !=====================================================================
        ! GRAUPEL REFLECTIVITY
        !=====================================================================
        if (qh >= QHMIN) then

            if (nh > CXMIN) then
                ! Two-moment graupel

                ! Estimate density if available
                if (present(vh)) then
                    if (vh > 0.0) then
                        hwdn = rho_air * qh / vh
                        hwdn = max(100.0_8, min(900.0_8, hwdn))
                    else
                        hwdn = HWDN1T
                    end if
                else
                    hwdn = HWDN1T
                end if

                qhw_use = 0.0
                if (present(qhw)) qhw_use = qhw

                if (lwetgraupel .and. qhw_use > QWMIN) then
                    ! Wet growth case
                    xvh = rho_air * qh / (hwdn * max(1.0e-3_8, nh))
                    xvh = max(XVHMN, min(XVHMX, xvh))
                    chw = rho_air * qh / (xvh * hwdn)
                else
                    ! Dry growth case
                    chw = nh
                end if

                if (chw > CXMIN) then
                    g1 = gamma_ratio(6.0_8 + ALPHAH_DEFAULT, &
                                     3.0_8 + ALPHAH_DEFAULT, &
                                     2.0_8 + ALPHAH_DEFAULT, &
                                     1.0_8 + ALPHAH_DEFAULT)

                    zx = g1 * (rho_air * qh)**2 / chw
                    ze = 1.0e18 * zx * (6.0 / (PI * 1000.0))**2
                    dtmph = ze
                end if
            end if
        end if

        !=====================================================================
        ! HAIL REFLECTIVITY
        !=====================================================================
        if (qhl >= QHLMIN) then

            if (nhl > CXMIN) then
                ! Two-moment hail

                ! Estimate density
                if (present(vhl)) then
                    if (vhl > 0.0) then
                        hldn = rho_air * qhl / vhl
                        hldn = max(300.0_8, min(900.0_8, hldn))
                    else
                        hldn = 800.0
                    end if
                else
                    hldn = 800.0
                end if

                qhlw_use = 0.0
                if (present(qhlw) .and. lwethail) then
                    qhlw_use = qhlw
                end if

                ! Weighted average of dielectric constant
                x = (0.224 * qhl + 0.776 * qhlw_use) / (qhl + 1.0e-30)

                ! Check if we have reflectivity moment
                if (present(zhl) .and. zhl > 0.0) then
                    dtmphl = 1.0e18 * x * zhl * (hldn / RWD)**2
                else
                    ! Use number concentration
                    g1 = gamma_ratio(6.0_8 + ALPHAHL_DEFAULT, &
                                     3.0_8 + ALPHAHL_DEFAULT, &
                                     2.0_8 + ALPHAHL_DEFAULT, &
                                     1.0_8 + ALPHAHL_DEFAULT)

                    zx = g1 * (rho_air * qhl)**2 / nhl
                    ze = 1.0e18 * zx * (6.0 / (PI * 1000.0))**2
                    dtmphl = ze
                end if
            end if
        end if

        !=====================================================================
        ! CLOUD ICE REFLECTIVITY
        !=====================================================================
        if (qi > 1.0e-12 .and. idbzci_use > 0) then

            if (idbzci_use == 1 .and. ni > 1.0) then
                ! Using number concentration
                vr = rho_air * qi / (900.0 * ni)
                dtmpi = 0.224 * 3.6e18 * (CINU + 2.0) * ni * vr**2 / &
                        (CINU + 1.0) * (900.0 / 1000.0)**2

            else if (idbzci_use == 2) then
                ! Based on total ice content
                if (qi >= 0.1e-3) then
                    gtmp = min(1.0_8, 1.0e3 * qi * rho_air)
                    dtmpi = 750.0 * gtmp**1.98
                end if
            end if
        end if

        !=====================================================================
        ! TOTAL REFLECTIVITY
        !=====================================================================
        dtmp_total = dtmpr + dtmps + dtmph + dtmphl + dtmpi

        ! Convert to dBZ
        if (dtmp_total > 0.0) then
            dbz = 10.0 * log10(dtmp_total)
        else
            dbz = -35.0  ! Minimum reflectivity
        end if

        ! Return component reflectivities if requested
        if (present(dbz_rain)) then
            if (dtmpr > 0.0) then
                dbz_rain = 10.0 * log10(dtmpr)
            else
                dbz_rain = -35.0
            end if
        end if

        if (present(dbz_snow)) then
            if (dtmps > 0.0) then
                dbz_snow = 10.0 * log10(dtmps)
            else
                dbz_snow = -35.0
            end if
        end if

        if (present(dbz_graupel)) then
            if (dtmph > 0.0) then
                dbz_graupel = 10.0 * log10(dtmph)
            else
                dbz_graupel = -35.0
            end if
        end if

        if (present(dbz_hail)) then
            if (dtmphl > 0.0) then
                dbz_hail = 10.0 * log10(dtmphl)
            else
                dbz_hail = -35.0
            end if
        end if

        if (present(dbz_ice)) then
            if (dtmpi > 0.0) then
                dbz_ice = 10.0 * log10(dtmpi)
            else
                dbz_ice = -35.0
            end if
        end if

    end subroutine compute_nssl_reflectivity

    !=========================================================================
    ! Helper function to compute gamma ratio for size distribution
    ! G(a1) * G(a3) / (G(a2) * G(a4))
    !=========================================================================
    function gamma_ratio(a1, a2, a3, a4) result(ratio)

        implicit none
        real(8), intent(in) :: a1, a2, a3, a4
        real(8) :: ratio
        real(8) :: gamma1, gamma2, gamma3, gamma4

        ! Use Stirling's approximation for large arguments
        ! or exact values for small arguments
        gamma1 = gamma_sp(a1)
        gamma2 = gamma_sp(a2)
        gamma3 = gamma_sp(a3)
        gamma4 = gamma_sp(a4)

        ratio = (gamma1 * gamma3) / (gamma2 * gamma4)

    end function gamma_ratio

    !=========================================================================
    ! Gamma function approximation for real arguments (non-recursive)
    ! Uses Lanczos approximation with argument shifting
    !=========================================================================
    function gamma_sp(x) result(g)

        implicit none
        real(8), intent(in) :: x
        real(8) :: g
        real(8), parameter :: PI_8 = 3.14159265358979323846d0
        real(8) :: xx, z, tmp, scale
        real(8), dimension(9), parameter :: coeff = &
            (/ 0.99999999999980993d0, &
               676.5203681218851d0, &
              -1259.1392167224028d0, &
               771.32342877765313d0, &
              -176.61502916214059d0, &
               12.507343278686905d0, &
              -0.13857109526572012d0, &
               9.9843695780195716d-6, &
               1.5056327351493116d-7 /)
        real(8) :: ser
        integer :: i

        xx = x
        scale = 1.0d0

        ! Shift argument up until xx >= 2.0
        do while (xx < 2.0d0)
            scale = scale / xx
            xx = xx + 1.0d0
        end do

        ! Lanczos approximation for xx >= 2.0
        z = xx - 1.0d0
        ser = coeff(1)
        do i = 2, 9
            ser = ser + coeff(i) / (z + real(i - 1, 8))
        end do
        tmp = z + 7.5d0
        g = sqrt(2.0d0 * PI_8) * tmp**(z + 0.5d0) * exp(-tmp) * ser

        ! Apply the scaling factor from argument shift
        g = g * scale

    end function gamma_sp

    !=========================================================================
    ! Lanczos approximation sum
    !=========================================================================
    function lanczos_sum(z) result(s)

        implicit none
        real(8), intent(in) :: z
        real(8) :: s
        real(8), dimension(9), parameter :: coeff = &
            (/ 0.99999999999980993d0, &
               676.5203681218851d0, &
              -1259.1392167224028d0, &
               771.32342877765313d0, &
              -176.61502916214059d0, &
               12.507343278686905d0, &
              -0.13857109526572012d0, &
               9.9843695780195716d-6, &
               1.5056327351493116d-7 /)
        integer :: i

        s = log(coeff(1))
        do i = 2, 9
            s = s + log(z + i - 1.5d0) - log(real(i - 1, 8)) + &
                log(coeff(i)) - (z + i - 1.5d0)
        end do

    end function lanczos_sum

end module nssl_reflectivity_calculations

