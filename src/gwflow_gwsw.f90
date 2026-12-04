      subroutine gwflow_gwsw(chan_id) !rtb gwflow

!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    this subroutine calculates the water exchange volume between the channel and the connected grid cells
!!    (exchange volumes are used in gwflow_simulate, in groundwater balance equations)
      
      use gwflow_module
      use hydrograph_module, only : ch_stor
      use sd_channel_module, only : sd_ch, ch_rcurv
      use constituent_mass_module
      
      implicit none

      integer, intent (in) :: chan_id    !       |channel number
      integer :: k                       !       |counter
      integer :: s                       !       |solute counter
      integer :: cell_id                 !       |cell in connection with the channel
      integer :: isalt                   !       |salt ion counter
      integer :: ics                     !       |constituent counter
      integer :: sol_index               !
      integer :: dum
      real :: chan_depth                 !m      |channel depth
      real :: chan_width                 !m      |channel width
      real :: chan_length                !m      |length of channel, in cell
      real :: bed_elev                   !m      |elevation of channel bed, in cell
      real :: bed_K                      !m/day  |hydraulic conductivity of channel bed, in cell
      real :: bed_thick                  !m      |thickness of channel bed, in cell
      real :: chan_stage                 !m      |elevation of water in channel, in cell
      real :: flow_area                  !m2     |groundwater flow area of water exchange, in cell
      real :: gw_head                    !m      |current groundwater head in cell
      real :: Q                          !m3/day |water exchange flow rate, calculated by Darcy's Law
      real :: head_diff                  !m      |head difference between channel stage and groundwater head
      real :: chan_volume                !m3     |water volume in channel before groundwater exchange occurs
      real :: chan_csol(100)             !g/m3   |solute concentration in channel water
      real :: solmass(100)               !g      |solute mass transferred
      real :: cond_sum                   !m2/day |sum of streambed conductances (K*A/b) of active connected cells
      real :: leng_sum                   !m      |channel length in active connected cells
      real :: ddep_dvol                  !1/m2   |change of channel depth per m3 exchanged during one day
      real :: damp                       !none   |semi-implicit factor applied to the exchange rate
      real :: g_chan                     !none   |channel-stage feedback gain (C * dd/dV)
      real :: g_cell                     !none   |groundwater-head feedback gain (C_cell / (Sy * A_cell))
      
      
      !current channel storage (m3)
      chan_volume = ch_stor(chan_id)%flo

      !characteristics of channel
      !depth (m) of water in channel: routed flow depth at the end of the previous routing step
      !(rating curve); sd_ch%chd is the bankfull channel depth and kept the stage at bankfull on
      !every day (issue #210), which suppressed groundwater discharge and overstated leakage
      chan_depth = max(0., ch_rcurv(chan_id)%out1%dep)
      chan_width = sd_ch(chan_id)%chw !width (m) of channel

      !semi-implicit coupling of the exchange to the channel stage and to the cell head.
      !Q = C*(h - s) is computed from the stage s of the previous routing step and the head h at the start
      !of the day, so an explicit exchange overshoots: a large discharge lowers the head and raises the
      !stage, which gives a small discharge the next day, etc. This produced a day-to-day oscillation of
      !the exchange and of the routed flow (lag-1 autocorrelation of daily changes about -0.8).
      !Linearised backward Euler in both states: Q = Q_explicit / (1 + C*dd/dV + C/(Sy*A_cell)), where
      !C = K*W*L/b is the streambed conductance (m2/day), dd/dV is the channel depth change per m3
      !exchanged during the day (at most 1/(W*L_reach); 0.6*d/(q*86400) for a flowing reach with a
      !Manning-type rating d ~ q**0.6) and Sy*A_cell is the storage of the cell per m of head.
      cond_sum = 0.
      leng_sum = 0.
      do k=1,gw_chan_info(chan_id)%ncon
        cell_id = gw_chan_info(chan_id)%cells(k)
        if(gw_state(cell_id)%stat == 1) then
          if(gw_chan_info(chan_id)%thck(k) > 0.) then
            cond_sum = cond_sum + gw_chan_info(chan_id)%hydc(k) * chan_width * &
                       gw_chan_info(chan_id)%leng(k) / gw_chan_info(chan_id)%thck(k)
          endif
          leng_sum = leng_sum + gw_chan_info(chan_id)%leng(k)
        endif
      enddo
      g_chan = 0.
      if(cond_sum > 0. .and. chan_width * leng_sum > 0.) then
        ddep_dvol = 1. / (chan_width * leng_sum)
        if(ch_rcurv(chan_id)%out1%flo_rate > 1.e-6 .and. chan_depth > 0.) then
          ddep_dvol = min(ddep_dvol, 0.6 * chan_depth / (ch_rcurv(chan_id)%out1%flo_rate * 86400.))
        endif
        g_chan = cond_sum * ddep_dvol
      endif
      
      !loop through the cells connected to the channel
      do k=1,gw_chan_info(chan_id)%ncon
        
        !cell in connection with the channel
        cell_id = gw_chan_info(chan_id)%cells(k)
        
        !only proceed if the cell is active
        if(gw_state(cell_id)%stat == 1) then 
        
          !characteristics of cell
          chan_length = gw_chan_info(chan_id)%leng(k)
          bed_elev = gw_chan_info(chan_id)%elev(k) - gw_bed_change
          bed_K = gw_chan_info(chan_id)%hydc(k)
          bed_thick = gw_chan_info(chan_id)%thck(k)
          
          !derived values
          chan_stage = bed_elev + chan_depth !stage of water in channel (m)
          flow_area = chan_width * chan_length !water exchange flow area (m2)

          !calculate flow exchange rate (m3/day) using Darcy's Law
          !head difference --> head gradient --> flow rate
          gw_head = gw_state(cell_id)%head
          Q = 0.
          if(gw_head < bed_elev) then
            head_diff = chan_depth
            Q =  bed_K * (head_diff / bed_thick) * flow_area !stream leakage (positive Q: entering aquifer)
          elseif (gw_head > chan_stage) then
            head_diff = gw_head - chan_stage
            Q = bed_K * (head_diff / bed_thick) * flow_area * (-1) !gw discharge (negative Q: leaving aquifer)
          elseif (gw_head > bed_elev .and. gw_head < chan_stage) then
            head_diff = chan_stage - gw_head 
            Q = bed_K * (head_diff / bed_thick) * flow_area !stream leakage (positive Q: entering aquifer)
          endif
          g_cell = 0.
          if(bed_thick > 0. .and. gw_state(cell_id)%spyd * gw_state(cell_id)%area > 0.) then
            g_cell = bed_K * flow_area / bed_thick / (gw_state(cell_id)%spyd * gw_state(cell_id)%area)
          endif
          damp = 1. / (1. + g_chan + g_cell)
          Q = Q * damp
          
          !store values in gwflow source/sink arrays
          if(Q < 0) then !aquifer --> channel
            !if ((Q*-1 == 1) >= gw_state(cell_id)%stor) then !can only remove what is there
            if (-Q  >= gw_state(cell_id)%stor) then !can only remove what is there
              !Q = gw_state(cell_id)%stor * (-1)
              Q = -gw_state(cell_id)%stor
            endif
            gw_ss(cell_id)%gwsw = gw_ss(cell_id)%gwsw + Q
            gw_state(cell_id)%stor = gw_state(cell_id)%stor + Q !update available groundwater in the cell
          else !channel --> aquifer 
            if(Q > ch_stor(chan_id)%flo) then !can only remove what is there
              Q = ch_stor(chan_id)%flo
            endif
            gw_ss(cell_id)%swgw = gw_ss(cell_id)%swgw + Q
          endif
          gw_ss_sum(cell_id)%gwsw = gw_ss_sum(cell_id)%gwsw + Q !track for annual values
          
          !store for channel object (positive value = water added to channel)
          ch_stor(chan_id)%flo = ch_stor(chan_id)%flo + (Q*(-1))
          
          !calculate solute mass (g/day) transported between cell and channel
          if (gw_solute_flag == 1) then
            chan_csol = 0.
            solmass = 0.
            if(Q < 0) then !mass leaving the cell (aquifer --> channel)
              do s=1,gw_nsolute !loop through the solutes
                solmass(s) = Q * gwsol_state(cell_id)%solute(s)%conc !g
                if(solmass(s) > gwsol_state(cell_id)%solute(s)%mass) then !can only remove what is there
                  solmass(s) = gwsol_state(cell_id)%solute(s)%mass
                endif
                gwsol_ss(cell_id)%solute(s)%gwsw = solmass(s)
                gwsol_ss_sum(cell_id)%solute(s)%gwsw = gwsol_ss_sum(cell_id)%solute(s)%gwsw + solmass(s)
              enddo  
              !add solute mass to channel
              ch_stor(chan_id)%no3 = ch_stor(chan_id)%no3 + (solmass(1)*(-1)/1000.) !kg
              ch_stor(chan_id)%solp = ch_stor(chan_id)%solp + (solmass(2)*(-1)/1000.) !kg
              sol_index = 2
              !salts
              if (gwsol_salt == 1) then
                do isalt=1,cs_db%num_salts
                  sol_index = sol_index + 1
                  ch_water(chan_id)%salt(isalt) = ch_water(chan_id)%salt(isalt) + (solmass(sol_index)*(-1)/1000.) !kg   
                enddo
              endif
              !constituents
              if (gwsol_cons == 1) then
                do ics=1,cs_db%num_cs
                  sol_index = sol_index + 1
                  ch_water(chan_id)%cs(ics) = ch_water(chan_id)%cs(ics) + (solmass(sol_index)*(-1)/1000.) !kg  
                enddo
              endif
            else !mass entering cell (channel --> aquifer)
              !calculate solute concentrations in channel water
              if(chan_volume > 10.) then
                chan_csol(1) = (ch_stor(chan_id)%no3 * 1000.) / chan_volume !no3 g/m3 in channel  
                chan_csol(2) = (ch_stor(chan_id)%solp * 1000.) / chan_volume !p g/m3 in channel  
                sol_index = 2
                !salts
                if (gwsol_salt == 1) then
                  do isalt=1,cs_db%num_salts
                    sol_index = sol_index + 1
                    chan_csol(sol_index) = (ch_water(chan_id)%salt(isalt)*1000.) / chan_volume !g/m3 in channel water        
                  enddo
                endif
                !constituents
                if (gwsol_cons == 1) then
                  do ics=1,cs_db%num_cs
                    sol_index = sol_index + 1
                    chan_csol(sol_index) = (ch_water(chan_id)%cs(ics)*1000.) / chan_volume !g/m3 in channel water
                    if(chan_csol(sol_index) < 0) then
                      dum = 10
                    endif
                  enddo
                endif
              endif
              !calculate mass (g)
              do s=1,gw_nsolute
                solmass(s) = Q * chan_csol(s)
              enddo
              !check against available solute mass in the channel
              !no3
              if((solmass(1)/1000.) > ch_stor(chan_id)%no3) then
                solmass(1) = ch_stor(chan_id)%no3 * 1000. !g
              endif
              ch_stor(chan_id)%no3 = ch_stor(chan_id)%no3 - (solmass(1)/1000.) !kg
              !p
              if((solmass(2)/1000.) > ch_stor(chan_id)%solp) then
                solmass(2) = ch_stor(chan_id)%solp * 1000. !g
              endif
              ch_stor(chan_id)%solp = ch_stor(chan_id)%solp - (solmass(2)/1000.) !kg
              sol_index = 2
              !salts
              if (gwsol_salt == 1) then
                do isalt=1,cs_db%num_salts
                  sol_index = sol_index + 1
                  if((solmass(sol_index)/1000.) > ch_water(chan_id)%salt(isalt)) then
                    solmass(sol_index) = ch_water(chan_id)%salt(isalt) * 1000. !g
                  endif 
                  ch_water(chan_id)%salt(isalt) = ch_water(chan_id)%salt(isalt) - (solmass(sol_index)/1000.) !kg
                enddo
              endif
              !constituents
              if (gwsol_cons == 1) then
                do ics=1,cs_db%num_cs
                  sol_index = sol_index + 1
                  if((solmass(sol_index)/1000.) > ch_water(chan_id)%cs(ics)) then
                    solmass(sol_index) = ch_water(chan_id)%cs(ics) * 1000. !g
                  endif  
                  ch_water(chan_id)%cs(ics) = ch_water(chan_id)%cs(ics) - (solmass(sol_index)/1000.) !kg
                enddo
              endif
              !store for mass balance calculations (in gwflow_simulate)
              do s=1,gw_nsolute !loop through the solutes
                gwsol_ss(cell_id)%solute(s)%swgw = solmass(s)
                gwsol_ss_sum(cell_id)%solute(s)%gwsw = gwsol_ss_sum(cell_id)%solute(s)%gwsw + solmass(s)
              enddo
            endif

          endif !end solutes
          
        endif !check if cell is active
      
      enddo !go to next cell 
          
      return
      end subroutine gwflow_gwsw      