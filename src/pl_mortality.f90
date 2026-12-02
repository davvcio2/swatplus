      subroutine pl_mortality
      
      use plant_data_module
      use basin_module
      use hru_module, only : ihru, ipl
      use plant_module
      use carbon_module
      use organic_mineral_mass_module
      
      implicit none 
      
      integer :: j              !none               |HRU number
      integer :: idp            !                   |
      real :: bm_dieoff
      real :: rto
      real :: rto1
               
      j = ihru
      idp = pcom(j)%plcur(ipl)%idplt
      
      !keep biomass below maximum - excess to residue (need to include c, n and p adjustments)
      bm_dieoff = (1. + pldb(idp)%bm_dieoff) * (pl_mass(j)%ab_gr(ipl)%m - (pldb(idp)%bmx_peren * 1000.))  !t/ha -> kg/ha
      if (bm_dieoff > 1.e-6 .and. pl_mass(j)%ab_gr(ipl)%m > bm_dieoff) then
          
        !! rto = fraction that dies, rto1 = fraction that stays alive. The old code kept the
        !! dying fraction (mass = rto * mass) and added the rest to residue after the mass had
        !! already been reduced (fixed the same way upstream)
        rto = bm_dieoff / pl_mass(j)%ab_gr(ipl)%m
        rto = amin1 (1., rto)
        rto1 = 1. - rto
        rto1 = max (0., rto1)
        
        !! add dead material to residue
        rsd1(j)%tot(ipl) = rsd1(j)%tot(ipl) + rto * pl_mass(j)%tot(ipl)
        
        !! partition all plant components by above ground ratio
        pl_mass(j)%tot(ipl) = rto1 * pl_mass(j)%tot(ipl)
        pl_mass(j)%ab_gr(ipl) = rto1 * pl_mass(j)%ab_gr(ipl)
        pl_mass(j)%leaf(ipl) = rto1 * pl_mass(j)%leaf(ipl)
        pl_mass(j)%stem(ipl) = rto1 * pl_mass(j)%stem(ipl)
        pl_mass(j)%seed(ipl) = rto1 * pl_mass(j)%seed(ipl)
        pl_mass(j)%root(ipl) = rto1 * pl_mass(j)%root(ipl)
      end if

      return
      end subroutine pl_mortality