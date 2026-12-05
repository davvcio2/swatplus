      subroutine sd_rating_curve (i)
      
      use sd_channel_module
      use channel_velocity_module
      use maximum_data_module
      !use hydrograph_module
      
      implicit none      

      integer, intent (in) :: i     !none           |counter  
      integer :: i_dep              !none           |counter
      integer :: ifp_dep            !none           |counter
      
      real :: a                     !m^2            |cross-sectional area of channel
      real :: b                     !m              |bottom width of channel
      real :: p                     !m              |wetting perimeter
      real :: rh                    !m              |hydraulic radius
      real :: qman                  !m^3/s or m/s   |flow rate or flow velocity
      real :: dep                   !               |
      real :: a_bf                  !               |
      real :: a_fp                  !m^2            |cross-sectional area on the flood plain
      real :: p_bf                  !               |
      real :: vol_bf                !m^3            |channel volume at bankfull depth
      real :: vel                   !               |
      real :: frac_abov             !               |depth above bankfull / bankfull depth
      real :: a_mc                  !m^2            |main-channel area (bankfull section + water column above it)
      real :: rh_mc                 !m              |main-channel hydraulic radius
      real :: p_fp                  !m              |wetted perimeter of the flood-plain wedges
      real :: rh_fp                 !m              |flood-plain hydraulic radius

      b = sd_ch(i)%chw - 2. * sd_ch(i)%chd * sd_ch(i)%chss
      !! check if bottom width (b) is < 0
      if (b <= 0.) then
        b = .5 * sd_ch(i)%chw
        b = Max(0., b)
        if (sd_ch(i)%chd > 1.e-9) then
          sd_ch(i)%chss = (sd_ch(i)%chw - b) / (2. * sd_ch(i)%chd)
        else
          sd_ch(i)%chss = 0.
        end if
      end if
      ch_rcurv(i)%wid_btm = b
      
      !! in-bank rating curve at 0.1, 0.2, ... 1.0 times bankfull depth. Ten points instead of two:
      !! depth and storage are interpolated linearly between points, and with only 0.1 and 1.0 bankfull
      !! the daily water depth at mid flows was underestimated by up to ~30% (depth ~ Q^0.6, not Q)
      ch_rcurv(i)%ibf = 10
      ch_rcurv(i)%npts = 15
      do i_dep = 1, ch_rcurv(i)%ibf
        dep = real(i_dep) / real(ch_rcurv(i)%ibf) * sd_ch(i)%chd
        !! chss is horizontal change per unit vertical change
        p = b + 2. * dep * Sqrt(1. + sd_ch(i)%chss ** 2)
        a = b * dep + sd_ch(i)%chss * dep ** 2
        if (p > 1.e-9 .and. a > 1.e-9) then
          rh = a / p
        else
          rh = 0.
        end if
        ch_rcurv(i)%elev(i_dep)%dep = dep
        ch_rcurv(i)%elev(i_dep)%wet_perim = p
        ch_rcurv(i)%elev(i_dep)%xsec_area = a
        
        ch_rcurv(i)%elev(i_dep)%top_wid = b + 2. * dep * sd_ch(i)%chss
        !! m2 = m * km * 1000 m/km
        ch_rcurv(i)%elev(i_dep)%surf_area = ch_rcurv(i)%elev(i_dep)%top_wid * sd_ch(i)%chl * 1000.
        ch_rcurv(i)%elev(i_dep)%vol = a * sd_ch(i)%chl * 1000.
        ch_rcurv(i)%elev(i_dep)%vol_ch = ch_rcurv(i)%elev(i_dep)%vol
        ch_rcurv(i)%elev(i_dep)%vol_fp = 0.
        
        ch_rcurv(i)%elev(i_dep)%flo_rate = Qman(a, rh, sd_ch(i)%chn, sd_ch(i)%chs)
        vel = Qman(1., rh, sd_ch(i)%chn, sd_ch(i)%chs)
        if (vel > 1.e-9) then
          ch_rcurv(i)%elev(i_dep)%ttime = sd_ch(i)%chl / (3.6 * vel)
        else
          ch_rcurv(i)%elev(i_dep)%ttime = 0.
        end if
        
        !! save bankfull depth and area for flood plain calculations
        if (i_dep == ch_rcurv(i)%ibf) then
          p_bf = p
          a_bf = a
          vol_bf = ch_rcurv(i)%elev(i_dep)%vol_ch
        end if
      end do
        
      !! flood-plain rating curve at 1.1, 1.2, 1.5, 2.0 and 3.0 times bankfull depth: compound section
      !! (divided-channel method). Main channel (bankfull section + the column of water above it, perimeter
      !! of the bankfull channel) conveys with chn; the two flood-plain wedges with fpn. Before, Manning with
      !! fpn was applied to the whole section, so the flow at 1.2 bankfull depth was far below bankfull flow
      !! (non-monotonic rating curve: depth jumped to >1.2 bankfull as soon as the bankfull flow was exceeded)
      do i_dep = 1, 5
        !! dep = depth above bankfull
        select case (i_dep)
        case (1); frac_abov = 0.1
        case (2); frac_abov = 0.2
        case (3); frac_abov = 0.5
        case (4); frac_abov = 1.
        case default; frac_abov = 2.
        end select
        dep = frac_abov * sd_ch(i)%chd
        !! fps is vertical change per unit horizontal change
        a_mc = a_bf + sd_ch(i)%chw * dep
        rh_mc = a_mc / Max(p_bf, 1.e-9)
        !! flood plain wedges - perimeter p^2 = dep^2 + width^2
        a_fp = dep ** 2 / sd_ch(i)%fps
        p_fp = 2. * Sqrt(dep ** 2 * (1. + 1. / (sd_ch(i)%fps ** 2)))
        rh_fp = a_fp / Max(p_fp, 1.e-9)
        a = a_mc + a_fp
        p = p_bf + p_fp
        ifp_dep = ch_rcurv(i)%ibf + i_dep
        ch_rcurv(i)%elev(ifp_dep)%dep = (1. + frac_abov) * sd_ch(i)%chd
        ch_rcurv(i)%elev(ifp_dep)%wet_perim = p
        ch_rcurv(i)%elev(ifp_dep)%xsec_area = a
        ch_rcurv(i)%elev(ifp_dep)%top_wid = sd_ch(i)%chw + 2. * dep / sd_ch(i)%fps
        !! m2 = m * km * 1000 m/km
        ch_rcurv(i)%elev(ifp_dep)%surf_area = ch_rcurv(i)%elev(ifp_dep)%top_wid * sd_ch(i)%chl * 1000.
        !! routing stores the channel up to bankfull; all excess water is flood-plain storage
        ch_rcurv(i)%elev(ifp_dep)%vol_ch = vol_bf
        ch_rcurv(i)%elev(ifp_dep)%vol_fp = (a - a_bf) * sd_ch(i)%chl * 1000.
        ch_rcurv(i)%elev(ifp_dep)%vol = ch_rcurv(i)%elev(ifp_dep)%vol_ch +  &
                                                    ch_rcurv(i)%elev(ifp_dep)%vol_fp
        ch_rcurv(i)%elev(ifp_dep)%flo_rate = Qman(a_mc, rh_mc, sd_ch(i)%chn, sd_ch(i)%chs) +   &
                                             Qman(a_fp, rh_fp, sd_ch(i)%fpn, sd_ch(i)%chs)
        !! travel time from the mean velocity of the compound section
        if (ch_rcurv(i)%elev(ifp_dep)%flo_rate > 1.e-9) then
          vel = ch_rcurv(i)%elev(ifp_dep)%flo_rate / a
          ch_rcurv(i)%elev(ifp_dep)%ttime = sd_ch(i)%chl / (3.6 * vel)
        else
          ch_rcurv(i)%elev(ifp_dep)%ttime = 0.
        end if
      end do

      return
      end subroutine sd_rating_curve
