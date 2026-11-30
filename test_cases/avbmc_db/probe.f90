module lj_reference
   use set_precision
   use configuration, only: box
   implicit none
   integer, parameter :: n = 4
   real(dkind), parameter :: rc = 1.6_dkind, shift = 4*(rc**(-12)-rc**(-6))
contains
   function dr2(x,y) result(d2)
      real(wp), intent(in) :: x(3), y(3)
      real(wp) :: d2, d(3)
      d = x-y
      d = (d-anint(d))*box
      d2 = sum(d*d)
   end function

   function pair_energy(x,y) result(e)
      real(wp), intent(in) :: x(3), y(3)
      real(dkind) :: e, d(3), d2, s6
      d = real(x,dkind)-real(y,dkind)
      d = (d-anint(d))*real(box,dkind)
      d2 = sum(d*d)
      e = 0
      if (d2 < rc**2) then
         s6 = max(d2,0.5_dkind**2)**(-3)
         e = 4*s6*(s6-1)-shift
      end if
   end function

   function total_energy(x) result(e)
      real(wp), intent(in) :: x(3,n)
      real(dkind) :: e
      integer :: i,j
      e = 0
      do i = 1,n
         do j = 1,i-1
            e = e+pair_energy(x(:,i),x(:,j))
         end do
      end do
   end function
end module

program probe
   use mod_avbmc
   use configuration, only: natoms, box, r, q, itype
   use rundata, only: avbmc, beta, avbmc_p_in, avbmc_rbind, avbmc_max_trials, avbmc_k_trials, &
                     avbmc_target_types, avbmc_move_types, cluster_threshold, bound_min_neighbors, asym_threshold, rcl
   use properties, only: En_tot
   use lj_reference
   implicit none
   integer :: steps, replicas, mask(n), suite
   character(32) :: arg, variant

   call get_command_argument(1,arg)
   read(arg,*) steps
   call get_command_argument(2,arg)
   read(arg,*) replicas
   call get_command_argument(3,variant)
   natoms = n
   allocate(r(0:3*n-1), q(0:4*n-1), itype(0:n-1))
   q = 0.0_wp
   q(0::4) = 1.0_wp
   itype = 0
   box = 7.2_wp
   beta = 1.0_wp/0.35_wp
   rcl = 1.35_wp
   avbmc_rbind = 1.5_wp
   avbmc = .true.
   avbmc_max_trials = 1
   avbmc_k_trials = 1
   avbmc_p_in = 0.5_wp
   cluster_threshold = 6
   bound_min_neighbors = 1
   asym_threshold = 0.5_wp
   avbmc_target_types = -1
   avbmc_move_types = -1
   mask = 1
   write(*,'(A,A)') 'VARIANT ', trim(variant)
   call witness()
   do suite = 1,merge(4,1,index(variant,'fixed_')==1)
      select case(suite)
      case(2)
         cluster_threshold = 2
         avbmc_p_in = 0.31_wp
      case(3)
         mask = [1,0,1,1]
         avbmc_target_types = 1
         avbmc_move_types = 2
         itype = [0,1,0,1]
      case(4)
         cluster_threshold = 6
         avbmc_p_in = 0.5_wp
         avbmc_target_types = -1
         avbmc_move_types = -1
         mask = 1
         itype = 0
      end select
      call enumerate(suite)
   end do
   if (steps > 0) call chains()

contains
   subroutine seed_rng(seed)
      integer, intent(in) :: seed
      integer :: length, i
      integer, allocatable :: seeds(:)
      call random_seed(size=length)
      allocate(seeds(length))
      seeds = [(seed + 27449*i, i=1,length)]
      call random_seed(put=seeds)
   end subroutine

   subroutine build(x,graph,edges,reverse_order)
      real(wp), intent(in) :: x(3,n)
      type(avbmc_graph), intent(out) :: graph
      logical, intent(out) :: edges(n,n)
      logical, intent(in) :: reverse_order
      logical :: reachable(n,n)
      integer :: i,j,k,cursor
      real(wp) :: d(3), contributions(3,n), d2
      allocate(graph%count(n), graph%offset(n), graph%component_size(n), graph%asymmetry(n))
      edges = .false.
      do i = 1,n
         do j = i+1,n
            if (mask(i)*mask(j) == 0) cycle
            edges(i,j) = dr2(x(:,i),x(:,j)) < rcl*rcl
            edges(j,i) = edges(i,j)
         end do
      end do
      reachable = edges
      do i = 1,n
         reachable(i,i) = .true.
      end do
      do k = 1,n
         do i = 1,n
            reachable(:,i) = reachable(:,i) .or. (reachable(:,k) .and. reachable(k,i))
         end do
      end do
      graph%count = count(edges,dim=1)
      graph%component_size = count(reachable,dim=1)
      graph%asymmetry = 0.0_wp
      allocate(graph%adj(sum(graph%count)))
      cursor = 1
      do i = 1,n
         graph%offset(i) = cursor
         contributions = 0.0_wp
         do k = 1,n
            j = k
            if (reverse_order) j = n+1-k
            if (.not. edges(j,i)) cycle
            graph%adj(cursor) = j
            cursor = cursor+1
            d = x(:,j)-x(:,i)
            d = (d-anint(d))*box
            d2 = sum(d*d)
            if (d2 > 0) contributions(:,j) = d/sqrt(d2)
         end do
         if (graph%count(i)>0) graph%asymmetry(i) = norm2(sum(contributions,dim=2))/graph%count(i)
      end do
   end subroutine

   subroutine route_weights(x,g,k,t,in_move,tw,sw)
      real(wp), intent(in) :: x(3,n)
      type(avbmc_graph), intent(in) :: g
      integer, intent(in) :: k,t
      logical, intent(in) :: in_move
      real(dkind), intent(out) :: tw(n),sw(n)
      logical :: inside
      integer :: i
      tw = 0
      sw = 0
      do i = 1,n
         if (all(avbmc_target_types==-1) .or. any(avbmc_target_types==itype(i-1)+1)) &
            tw(i) = avbmc_target_weight(k,i,g,mask,cluster_threshold,bound_min_neighbors,asym_threshold)
         if (i == t) cycle
         if (.not. all(avbmc_move_types==-1) .and. .not. any(avbmc_move_types==itype(i-1)+1)) cycle
         inside = dr2(x(:,i),x(:,t)) < avbmc_rbind**2
         if (inside .eqv. in_move) cycle
         sw(i) = avbmc_source_weight(k,in_move,i,g,mask,cluster_threshold,bound_min_neighbors,asym_threshold)
      end do
   end subroutine

   subroutine replay(x,g,k,t,d,j,tw,sw,destination)
      real(wp), intent(in) :: x(3,n), destination(3)
      type(avbmc_graph), intent(in) :: g
      integer, intent(in) :: k,t,d,j
      real(dkind), intent(in) :: tw(n),sw(n)
      r = reshape(x,[3*n])
      probe_draw_count = 0
      probe_route = 0
      probe_draws = 0.5_wp
      probe_draws(1) = (2*k-1)*0.25_wp
      probe_draws(2) = real((sum(tw(:t-1))+tw(t)/2)/sum(tw),wp)
      if (d == 1) then
         probe_draws(3) = avbmc_p_in/2
      else
         probe_draws(3) = (1+avbmc_p_in)/2
      end if
      if (j > 0) probe_draws(4) = real((sum(sw(:j-1))+sw(j)/2)/sum(sw),wp)
      probe_position = destination
      call attempt_avbmc_pair_moves(g%count,g%offset,g%adj,mask,1)
   end subroutine

   subroutine witness()
      integer, parameter :: kernel=1, t=2, j=1
      integer :: i
      real(wp) :: x(3,n), y(3,n)
      logical :: edge_x(n,n), edge_y(n,n)
      type(avbmc_graph) :: gx,gy
      real(dkind) :: tx(n),sx(n),ty(n),sy(n),vin,vout,q_forward,q_reverse,expected_ratio, &
                     expected_a,a_forward,a_reverse,beta_du,weighted_forward,weighted_reverse

      x(:,1) = [0.75_wp,0.75_wp,0.75_wp]
      x(:,2) = [0.25_wp,0.25_wp,0.25_wp]
      x(:,3) = [0.75_wp,0.25_wp,0.75_wp]
      x(:,4) = [0.25_wp,0.75_wp,0.75_wp]
      y = x
      y(1,j) = x(1,t)+1.33_wp/box(0)
      y(2:3,j) = x(2:3,t)
      call build(x,gx,edge_x,.false.)
      call build(y,gy,edge_y,.false.)
      probe_forced = .true.
      call seed_rng(601)
      call route_weights(x,gx,kernel,t,.true.,tx,sx)
      call route_weights(y,gy,kernel,t,.false.,ty,sy)
      call replay(x,gx,kernel,t,1,j,tx,sx,y(:,j))
      if (any(probe_route/=[kernel,t,1,j])) error stop 'wrong witness route'
      a_forward = probe_a
      expected_ratio = (ty(t)/sum(ty)*sy(j)/sum(sy))/(tx(t)/sum(tx)*sx(j)/sum(sx))
      vin = 4*acos(-1.0_dkind)/3*real(avbmc_rbind,dkind)**3
      vout = product(real(box,dkind))-vin
      q_forward = 0.25_dkind*tx(t)/sum(tx)*sx(j)/sum(sx)/vin
      q_reverse = 0.25_dkind*ty(t)/sum(ty)*sy(j)/sum(sy)/vout
      beta_du = real(beta,dkind)*(total_energy(y)-total_energy(x))
      expected_a = exp(-beta_du)*q_reverse/q_forward

      write(*,'(A,4(I0,1X),A,4(I0,1X))') 'witness y degree code ',probe_y%count,' rebuilt ',gy%count
      write(*,'(A,2(ES16.8,1X))') 'witness discrete proposal ratio code/rebuilt ',probe_ratio,expected_ratio
      write(*,'(A,2(ES16.8,1X))') 'witness unclipped a code/rebuilt ',a_forward,expected_a
      write(*,'(A,2(ES16.8,1X))') 'witness route densities forward/reverse ',q_forward,q_reverse
      call replay(y,gy,kernel,t,2,j,ty,sy,x(:,j))
      if (any(probe_route/=[kernel,t,2,j])) error stop 'wrong reverse witness route'
      a_reverse = probe_a
      weighted_forward = q_forward*min(1.0_dkind,a_forward)
      weighted_reverse = exp(-beta_du)*q_reverse*min(1.0_dkind,a_reverse)
      write(*,'(A,2(ES16.8,1X))') 'witness fluxes forward/reverse, divided by pi(x) ',weighted_forward,weighted_reverse
      if (index(variant,'fixed_')==1 .or. avbmc_geometry_bias==0) then
         if (abs(weighted_forward/weighted_reverse-1)>1e-6_dkind) error stop 'witness should balance'
      else
         if (abs(weighted_forward/weighted_reverse-0.6_dkind)>1e-6_dkind) error stop 'witness should fail'
      end if

      ! Only target 2 changes its sphere membership for this moved particle.
      do i = 3,n
         if (min(dr2(x(:,i),x(:,j)),dr2(y(:,i),y(:,j))) < avbmc_rbind**2) error stop 'extra witness target'
      end do
      call route_weights(x,gx,2,t,.true.,tx,sx)
      call route_weights(y,gy,2,t,.false.,ty,sy)
      q_forward = 0.25_dkind*tx(t)/sum(tx)*sx(j)/sum(sx)/vin
      q_reverse = 0.25_dkind*ty(t)/sum(ty)*sy(j)/sum(sy)/vout
      call replay(x,gx,2,t,1,j,tx,sx,y(:,j))
      if (any(probe_route/=[2,t,1,j])) error stop 'wrong kernel-2 witness route'
      weighted_forward = weighted_forward+q_forward*min(1.0_dkind,probe_a)
      call replay(y,gy,2,t,2,j,ty,sy,x(:,j))
      if (any(probe_route/=[2,t,2,j])) error stop 'wrong reverse kernel-2 witness route'
      weighted_reverse = weighted_reverse+exp(-beta_du)*q_reverse*min(1.0_dkind,probe_a)
      write(*,'(A,2(ES16.8,1X))') 'witness total fluxes over both kernels, divided by pi(x) ', &
                                 weighted_forward,weighted_reverse
      if (index(variant,'fixed_')==1 .or. avbmc_geometry_bias==0) then
         if (abs(weighted_forward/weighted_reverse-1)>1e-6_dkind) error stop 'total flux should balance'
      else
         if (abs(weighted_forward/weighted_reverse-0.75_dkind)>1e-6_dkind) error stop 'total flux should fail'
      end if
      probe_forced = .false.
   end subroutine

   subroutine enumerate(suite)
      integer, intent(in) :: suite
      integer :: sample,d,k,t,j,i,m,idx,first,last,pairs, graph_checks, balance_checks, empty_checks
      integer :: rejected, nonzero(2,2), graph_bad, ratio_bad, flux_bad
      real(wp) :: x(3,n),y(3,n),u(3)
      logical :: edge_x(n,n),edge_y(n,n),row(n), overlap, same_graph
      real(dkind) :: tx(n),sx(n),ty(n),sy(n), volumes(2), pd(2), fwd, rev, ratio, delta, &
                     max_ratio, max_accept, max_flux, max_asym, log_a, log_reverse, flux
      type(avbmc_graph) :: gx,gy

      probe_forced = .true.
      call seed_rng(4107+13*suite)
      graph_checks = 0
      balance_checks = 0
      empty_checks = 0
      rejected = 0
      nonzero = 0
      graph_bad = 0
      ratio_bad = 0
      flux_bad = 0
      max_ratio = 0
      max_accept = 0
      max_flux = 0
      max_asym = 0
      volumes(1) = 4*acos(-1.0_dkind)/3*real(avbmc_rbind,dkind)**3
      volumes(2) = product(real(box,dkind))-volumes(1)
      pd = [real(avbmc_p_in,dkind),1.0_dkind-real(avbmc_p_in,dkind)]
      do sample = 1,merge(12,500,suite==4)
         call random_number(x)
         pairs = mod(sample,4)
         do i = 1,pairs
            call random_number(u)
            x(:,i+1) = modulo(x(:,i)+[1.0_wp+0.28_wp*u(1),0.25_wp*(u(2)-0.5_wp), &
                                      0.25_wp*(u(3)-0.5_wp)]/box,1.0_wp)
         end do
         if (suite == 4) then
            ! rcl/rbind and cell-cut stresses using representable neighbors of a cutoff.
            x(:,1) = [0.0_wp,0.5_wp,0.5_wp]
            x(:,2) = x(:,1)
            x(1,2) = merge(rcl,avbmc_rbind,sample<=6)/box(0)
            if (mod(sample,3)==1) x(1,2) = nearest(x(1,2),-1.0_wp)
            if (mod(sample,3)==2) x(1,2) = nearest(x(1,2),1.0_wp)
            if (mod(sample,2)==0) x(1,1) = nearest(x(1,1),1.0_wp)
         end if
         if (any([(any([(dr2(x(:,i),x(:,j)) < 0.85_wp**2,j=1,i-1)]), i=2,n)])) cycle
         call build(x,gx,edge_x,mod(sample,2)==0)
         do k = 1,2
            do t = 1,n
               do d = 1,2
                  call route_weights(x,gx,k,t,d==1,tx,sx)
                  if (tx(t)==0) cycle
                  if (sum(sx)==0) then
                     call replay(x,gx,k,t,d,0,tx,sx,x(:,t))
                     if (probe_draw_count/=3 .or. any(probe_route/=0)) error stop 'empty source set'
                     empty_checks = empty_checks+1
                     cycle
                  end if
                  do j = 1,n
                     if (sx(j)==0) cycle
                     do m = 1,4
                        y = x
                        call avbmc_trial_position(x(:,t),box,avbmc_rbind,d==1,y(:,j))
                        call replay(x,gx,k,t,d,j,tx,sx,y(:,j))
                        if (all(probe_route==0)) then
                           if (probe_draw_count/=4) error stop 'unexpected early exit'
                           overlap = .false.
                           do i = 1,n
                              if (i /= j .and. dr2(y(:,i),y(:,j)) < 0.5_wp**2) overlap = .true.
                           end do
                           if (.not. overlap) then
                              if (real(beta,dkind)*(total_energy(y)-total_energy(x)) < 700.0_dkind) &
                                 error stop 'nonzero trial rejected before acceptance'
                           end if
                           rejected = rejected+1
                           cycle
                        end if
                        if (any(probe_route/=[k,t,d,j]) .or. probe_draw_count/=6) error stop 'forward selection'
                        if (sum(probe_lists)/=count(sx>0)+probe_lists(d)) error stop 'source count'
                        call build(y,gy,edge_y,mod(sample,2)/=0)
                        same_graph = all(probe_y%count==gy%count) .and. all(probe_y%offset==gy%offset) .and. &
                                     all(probe_y%component_size==gy%component_size)
                        do i = 1,n
                           row = .false.
                           first = probe_y%offset(i)
                           last = first+probe_y%count(i)-1
                           do idx = first,last
                              row(probe_y%adj(idx)) = .true.
                           end do
                           same_graph = same_graph .and. all(row .eqv. edge_y(:,i))
                        end do
                        if (.not. same_graph) graph_bad = graph_bad+1
                        max_asym = max(max_asym,real(maxval(abs(probe_y%asymmetry-gy%asymmetry)),dkind))
                        graph_checks = graph_checks+1
                        call route_weights(y,gy,k,t,d/=1,ty,sy)
                        if (sy(j)==0) error stop 'reverse source eligibility'
                        if (count(sy>0)/=probe_lists(d)+1) error stop 'reverse source count'
                        fwd = 0.5_dkind*pd(d)*tx(t)/sum(tx)*sx(j)/sum(sx)/volumes(d)
                        rev = 0.5_dkind*pd(3-d)*ty(t)/sum(ty)*sy(j)/sum(sy)/volumes(3-d)
                        ratio = (ty(t)/sum(ty)*sy(j)/sum(sy))/(tx(t)/sum(tx)*sx(j)/sum(sx))
                        max_ratio = max(max_ratio,abs(probe_ratio/ratio-1))
                        if (abs(probe_ratio/ratio-1)>1e-10_dkind) ratio_bad = ratio_bad+1
                        ! Exclude numerically extreme LJ states from two-way flux comparison.
                        ! The accepted test states still include dU from both signs and both directions.
                        delta = real(beta,dkind)*(total_energy(y)-total_energy(x))
                        if (abs(delta) > 40) cycle
                        log_a = log(probe_a)
                        max_accept = max(max_accept,abs(log_a-(log(rev/fwd)-delta)))
                        call replay(y,gy,k,t,3-d,j,ty,sy,x(:,j))
                        if (any(probe_route/=[k,t,3-d,j])) error stop 'reverse selection'
                        max_ratio = max(max_ratio,abs(probe_ratio*ratio-1))
                        if (abs(probe_ratio*ratio-1)>1e-10_dkind) ratio_bad = ratio_bad+1
                        log_reverse = log(probe_a)
                        flux = log(fwd)+min(0.0_dkind,log_a) - (log(rev)-delta+min(0.0_dkind,log_reverse))
                        max_flux = max(max_flux,abs(flux))
                        if (abs(flux)>1e-4_dkind) flux_bad = flux_bad+1
                        nonzero(k,d) = nonzero(k,d)+1
                        balance_checks = balance_checks+1
                     end do
                  end do
               end do
            end do
         end do
      end do
      if (index(variant,'fixed_')==1) then
         if (graph_bad+ratio_bad+flux_bad /= 0 .or. max_asym>1e-6_dkind .or. max_accept>1e-4_dkind) &
            error stop 'corrected source exceeded tolerance'
      else if (graph_bad==0 .or. ((ratio_bad+flux_bad==0) .neqv. (avbmc_geometry_bias==0))) then
         error stop 'original source did not reproduce expected failures'
      end if
      write(*,'(A,I0,A,4(I0,1X))') 'suite ',suite,' graph/balance/empty/overlap-or-underflow ', &
          graph_checks,balance_checks,empty_checks,rejected
      write(*,'(A,4(ES11.3,1X),A,4(I0,1X))') 'max ratio/log(a)/log(flux)/asym errors ', &
          max_ratio,max_accept,max_flux,max_asym,' counts k1-in/k2-in/k1-out/k2-out ', nonzero
      write(*,'(A,3(I0,1X))') 'failed graph/ratio (forward and reverse)/flux checks ',graph_bad,ratio_bad,flux_bad
      probe_forced = .false.
   end subroutine

   subroutine chains()
      integer :: mode,replica,step,j,i,done
      real(wp) :: x(3,n), y(3,n),draw(3),u
      real(dkind) :: e, trial_e, accum(5), values(5,replicas), mean(5), sem(5), reference(5), reference_sem(5)
      logical :: edge(n,n)
      type(avbmc_graph) :: graph
      do mode = 0,2
         if (mode==0 .and. variant/="original_4") cycle
         avbmc_k_trials = 1
         if (mode==2) avbmc_k_trials = 5
         do replica = 1,replicas
            call seed_rng(345+1031*replica+30013*mode+100003*int(avbmc_geometry_bias) &
                          +merge(500009,0,index(variant,'fixed_')==1))
            x = reshape([0.12_wp,0.08_wp,0.15_wp,1.24_wp,0.08_wp,0.15_wp, &
                         0.68_wp,-0.87_wp,0.35_wp,0.68_wp,0.41_wp,-0.86_wp],[3,n])
            x = modulo(x/spread(box,2,n),1.0_wp)
            r = reshape(x,[3*n])
            e = total_energy(x)
            En_tot = e
            accum = 0
            done = 0
            do step = 1,steps+steps/5
               if (mode==0) then
                  call random_number(u)
                  j = 1+int(n*u)
                  call random_number(draw)
                  y = x
                  y(:,j) = modulo(x(:,j)+0.12_wp*(2*draw-1)/box,1.0_wp)
                  trial_e = total_energy(y)
                  call random_number(u)
                  if (u < exp(min(0.0_dkind,-real(beta,dkind)*(trial_e-e)))) then
                     x = y
                     e = trial_e
                  end if
               else
                  call build(x,graph,edge,.false.)
                  call attempt_avbmc_pair_moves(graph%count,graph%offset,graph%adj,mask,step)
                  x = reshape(r,[3,n])
                  e = En_tot
               end if
               if (step <= steps/5 .or. mod(step,20)/=0) cycle
               call build(x,graph,edge,.false.)
               accum(1) = accum(1)+e/n
               do i = 1,n
                  accum(i+1) = accum(i+1)+real(count(graph%component_size==i),dkind)/n
               end do
               done = done+1
            end do
            values(:,replica) = accum/done
         end do
         mean = sum(values,dim=2)/replicas
         sem = sqrt(sum((values-spread(mean,2,replicas))**2,dim=2)/max(1,replicas-1)/replicas)
         write(*,'(A,I0,A,5(F11.6,1X))') 'chain mode ',mode,' U/N, f1..f4 ',mean
         write(*,'(A,5(F11.6,1X))') '                  replica SE ',sem
         if (mode==0) then
            reference = mean
            reference_sem = sem
            open(unit=11,file='plain.txt',status='replace')
            write(11,*) reference,reference_sem
            close(11)
         else
            open(unit=11,file='plain.txt',status='old')
            read(11,*) reference,reference_sem
            close(11)
            if (replicas>1) write(*,'(A,5(F11.3,1X))') '          z versus plain MC ', &
                          (mean-reference)/sqrt(reference_sem**2+sem**2)
         end if
      end do
   end subroutine
end program

subroutine calc_single_particle_energy(id_atom,r_pos,e_total,is_overlap,q_pos)
   use lj_reference
   use configuration, only: r
   implicit none
   integer, intent(in) :: id_atom
   real(wp), intent(in) :: r_pos(3)
   real(wp), intent(in), optional :: q_pos(4)
   real(wp), intent(out) :: e_total
   logical, intent(out) :: is_overlap
   real(dkind) :: e
   integer :: i
   e = 0
   is_overlap = .false.
   do i = 1,n
      if (i==id_atom) cycle
      if (dr2(r_pos,r(3*(i-1):3*(i-1)+2))<0.5_wp**2) is_overlap = .true.
      e = e+pair_energy(r_pos,r(3*(i-1):3*(i-1)+2))
   end do
   e_total = real(e,wp)
end subroutine

! The probe owns reduced coordinates. It has no checkerboard or CUDA state.
subroutine Convert_CB_RU()
end subroutine

subroutine update_single_particle_cell(id_atom,r_old,r_new)
   use set_precision
   implicit none
   integer, intent(in) :: id_atom
   real(wp), intent(in) :: r_old(3),r_new(3)
end subroutine

subroutine repopulate_checkerboard_cells()
end subroutine

subroutine CB_system_energy_GPU(dummy)
   use lj_reference
   use configuration, only: r
   use properties, only: En_tot
   implicit none
   integer, intent(in) :: dummy
   En_tot = total_energy(reshape(r,[3,n]))
end subroutine
