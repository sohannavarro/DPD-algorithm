! Sohan Navarro Costa


program main
        implicit none
        integer :: n_configurations, m, seed, n_atoms, i, nf
        real(8) :: delta_t, rho, temperature, g, rc, mass, a, lambda, size
        real(8) :: potential_energy, kinetic_energy, random
        real(8), allocatable :: positions(:,:), velocities(:,:), acceleration(:,:) 
        character(30) :: output_energy, output_temperature

        call read_input_var(n_configurations, delta_t, m, rho,&
        temperature, g, rc, mass, a, lambda, seed)
        
        call setr1279(seed)

        n_atoms = m**3
        size = (float(n_atoms)/rho)**(1.d0/3.d0) 
        nf = 3*n_atoms-3
        !print*,'natoms = ',n_atoms
        
        allocate(positions(3, n_atoms))
        allocate(velocities(3, n_atoms))
        allocate(acceleration(3, n_atoms))

        call generate_dist(n_atoms,size,positions,m)
        call initial_velocities(n_atoms,velocities,temperature,mass)
      
        call write_initial_config(n_atoms,positions,velocities)
        close(22)
      
        output_energy = 'energies.dat'
        output_temperature = 'temperatures.dat'
        
        print*,repeat('*',15),'Parameters',repeat('*',15)
        print*,'Size = ', size
        print*,'Temperature = ', temperature
        print*,'Gamma = ', g
        print*,'Delta t = ', delta_t
        print*,repeat('*',40) 
        !print*, repeat('*', 30)
        !print*, 'Entering configurations loop'
        !print*, repeat('*', 30)
        !open(50, file = 'rand.dat')
        do i = 1, n_configurations
                call forces(n_atoms,positions,velocities,size,acceleration,rc,temperature,&
                        g,a,potential_energy,delta_t,random)
                !call dpd_update_fake(n_atoms, positions, velocities, acceleration, delta_t, &
                !     temperature, size, rc, g, a, potential_energy)
                call dpd_update(n_atoms,positions,velocities,acceleration,delta_t,temperature,&
                        potential_energy,size,rc,g,a,lambda,random)
                !write(50,*) random
                !print*, 'Velocity module of particle 1: ', dsqrt(dot_product(velocities(:,1),velocities(:,1)))
                call calc_kinetic_energy(n_atoms,velocities,kinetic_energy,mass)
                call write_e_t(i,potential_energy,kinetic_energy,output_energy,output_temperature,nf)
                call write_config(n_atoms, positions)
        end do
 
        !close(50)
        close(15)
        close(10)
        close(20)
        stop
end program

        
subroutine read_input_var(n_configurations, delta_t, m, rho,&
        temperature, g, rc, mass, a, lambda, seed)
        implicit none
        integer, intent(inout) :: n_configurations, m, seed
        real(8), intent(inout) :: delta_t, rho, temperature, g, rc, mass, a, lambda
            
        open(1,file='dpd.dades',status='old')
                read(1,*) n_configurations
                read(1,*) delta_t
                read(1,*) m
                read(1,*) rho
                read(1,*) temperature
                read(1,*) g
                read(1,*) rc
                read(1,*) mass
                read(1,*) a
                read(1,*) lambda
                read(1,*) seed
        close(1)
end subroutine


!*********************************************************
!*********************************************************
!c              subroutine write_config
!*********************************************************
!*********************************************************

subroutine write_initial_config(n_atoms,positions,velocities)
        implicit none 
        integer, intent(in) :: n_atoms
        real(8), intent(inout):: positions(3,n_atoms),velocities(3,n_atoms)
        integer :: ic, l

        open(22,file='conf_initial.xyz',status='unknown')
        write(22,*) n_atoms
        write(22,*)
        do ic = 1, n_atoms
                write(22,*) 'A', (positions(l,ic),l=1,3)
                write(22,*) (velocities(l,ic),l=1,3)
        end do
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine write_config
!*********************************************************
!*********************************************************
subroutine write_config(n_atoms,positions)
        implicit none
        integer, intent(in) :: n_atoms
        real(8), intent(in):: positions(3,n_atoms)
        integer :: ic, l

        open(15,file='trajectory.xyz',status='unknown')
        write(15,*) n_atoms
        write(15,*)
        do ic = 1, n_atoms
                write(15,*) 'A', (positions(l,ic),l=1,3)
        end do
end subroutine


!*********************************************************
!*********************************************************
!c              subroutine generate_dist
!*********************************************************
!*********************************************************
!c     Generates a simple cubic distribution of atoms in a
!c     space given the number of atoms and the size of the
!c     cube

subroutine generate_dist(n_atoms, size, positions, m)
        implicit none
        !include 'dpd.dim'
        integer, intent(in) :: n_atoms, m
        real(8), intent(in) :: size
        real(8), intent(inout) :: positions(3, n_atoms)
        integer :: ind, i, j, k

        ind = 1
        do i = 1, m
                do j = 1, m
                        do k = 1, m
                                positions(1,ind) = float(i-1)*size/m
                                positions(2,ind) = float(j-1)*size/m
                                positions(3,ind) = float(k-1)*size/m
                                ind = ind + 1
                        end do
                end do
      end do
end subroutine

!********************************************************
!********************************************************
!c              subroutine initial_velocities
!********************************************************
!********************************************************
!c     Subroutine that sets the initial velocities of the
!c     system, and assures that the total momentum is zero.

subroutine initial_velocities(n_atoms, velocities, temperature, mass)
        implicit none
        integer, intent(in) :: n_atoms
        real(8), intent(in) :: temperature, mass
        real(8), intent(inout) :: velocities(3, n_atoms)
        real(8) :: velocity_cm(3), sigma, z0, z1
        !include 'dpd.dim'
        integer :: i, l
      
        velocity_cm = 0
        sigma = sqrt(temperature)

        do i = 1, n_atoms
                do l = 1, 3
                        call gaussian_rand(sigma,z0,z1)
                        velocities(l,i) = z0
                        velocity_cm(l) = velocity_cm(l) + velocities(l,i)*mass
                end do
        end do
        velocity_cm = velocity_cm/(n_atoms*mass)
      ! Remove velocity of the CM in order to avoid 
      ! the draft velocity

        do i = 1, n_atoms
                do l = 1, 3
                        velocities(l,i) = velocities(l,i) - velocity_cm(l)
                end do
        end do
end subroutine


!*********************************************************
!*********************************************************
!c              subroutine forces
!*********************************************************
!*********************************************************

subroutine forces(n_atoms,positions,velocities,size,acceleration,rc,temperature,&
                g,a,potential_energy,delta_t,random)
        implicit none
        integer, intent(in) :: n_atoms
        real(8), intent(in) :: size, rc, temperature, g, a, delta_t
        real(8), intent(inout) :: positions(3, n_atoms), velocities(3, n_atoms)
        real(8), intent(inout) :: acceleration(3, n_atoms), potential_energy, random
        integer :: ic, jc
        real(8) :: potential

        acceleration = 0.d0
        potential_energy = 0.d0 
       
        do ic = 1, n_atoms - 1
                do jc = ic+1,n_atoms
                        call soft_potential(n_atoms,ic,jc,positions,size,acceleration,&
                                rc,a,potential)
                        call dissipative_force(n_atoms,ic,jc,positions,velocities,g,&
                                acceleration,rc,size)
                        call random_force(n_atoms,ic,jc,positions,g,acceleration,rc,&
                                temperature,delta_t,size,random)
                        potential_energy = potential_energy + potential
                       ! print*, 'Force_i = ', acceleration(:,ic)
                       ! print*, 'Force_j = ', acceleration(:,jc)
                end do
        end do
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine soft_potential 
!********************************************************
!*********************************************************
!c       Defines the conservative potential with which 
!c       Coarse-grained particles interact, that is a soft
!c       potential defined by a cut-off radius

subroutine soft_potential(n_atoms,ic,jc,positions,size,acceleration,rc,a,potential)
        implicit none
        integer, intent(in) :: ic, jc, n_atoms
        real(8), intent(in) :: size, rc, a
        real(8), intent(inout) :: positions(3, n_atoms), acceleration(3, n_atoms), potential
        integer :: l
        real(8) :: r, r_squared, r_ijl, r_ij(3), e_ij(3), force

        r_squared = 0.d0
        do l = 1,3
                r_ijl = positions(l,jc) - positions(l,ic)
                r_ij(l) = r_ijl - size*dnint(r_ijl/size)
                r_squared = r_squared + r_ij(l)*r_ij(l)
        end do

        r = dsqrt(r_squared)
        e_ij = r_ij/r

        if (r .gt. 0.0d0 .and. r .lt. rc) then
                potential = 0.5d0*a*rc*(1-r/rc)**2
                force = -a*(1-r/rc)        
                do l = 1, 3
                        acceleration(l,ic) = acceleration(l,ic) + force*e_ij(l)
                        acceleration(l,jc) = acceleration(l,jc) - force*e_ij(l)
                end do
        end if
        !print*, 'Force_i = ', force*e_ij(:)
        !print*, 'Force_j = ', acceleration(:,jc)

end subroutine

!*********************************************************
!*********************************************************
!c              subroutine dissipative_force 
!********************************************************
!*********************************************************
!c       Defines the conservative potential with which 
!c       Coarse-grained particles interact, that is a soft
!c       potential defined by a cut-off radius

subroutine dissipative_force(n_atoms,ic,jc,positions,velocities,g,acceleration,rc,size)
        integer, intent(in) :: n_atoms, ic, jc
        real(8), intent(in) :: g, rc, size
        real(8), intent(inout) :: positions(3, n_atoms), velocities(3, n_atoms),&
                acceleration(3, n_atoms)
        real(8) :: r_ij(3), v_ij(3), e_ij(3), r_ijl, r, w, prod, force
        integer :: l
!        r_ij = positions(:,jc)-positions(:,ic)
        ! PBC should be applied here
        do l = 1,3
                r_ijl = positions(l,jc) - positions(l,ic)
                r_ij(l) = r_ijl - size*dnint(r_ijl/size)
        end do

        v_ij = velocities(:,jc)-velocities(:,ic)
        r = dsqrt(dot_product(r_ij,r_ij))

        if (r .gt. 0.0d0 .and. r .lt. rc) then
                w = (1-r/rc)**2
                e_ij = r_ij/r
        else
                w = 0
                e_ij = 0
        end if

        prod = dot_product(e_ij,v_ij)
        force = -g*w*prod
 
        acceleration(:,ic) = acceleration(:,ic) - force*e_ij
        acceleration(:,jc) = acceleration(:,jc) + force*e_ij
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine random_force 
!********************************************************
!*********************************************************
!c       Defines the conservative potential with which 
!c       Coarse-grained particles interact, that is a soft
!c       potential defined by a cut-off radius

subroutine random_force(n_atoms,ic,jc,positions,g,acceleration,rc,&
                temperature,delta_t,size,random)
        implicit none
        integer, intent(in) :: n_atoms, ic, jc
        real(8), intent(in) :: g, rc, temperature, delta_t, size
        real(8), intent(inout) :: positions(3, n_atoms), acceleration(3, n_atoms), random
        real(8) :: r_ij(3), e_ij(3), r_ijl, r, w, force, random1, random2, sigma
        integer :: l
        !r_ij = positions(:,jc)-positions(:,ic)
        ! PBC should be applied here
        do l = 1,3
                r_ijl = positions(l,jc) - positions(l,ic)
                r_ij(l) = r_ijl - size*dnint(r_ijl/size)
        end do

        r = dsqrt(dot_product(r_ij,r_ij))
        

        if (r .gt. 0.0d0 .and. r .lt. rc) then
                w = (1-r/rc)
                e_ij = r_ij/r
        else
                w = 0
                e_ij = 0
        end if
        
        sigma = dsqrt(2*g*temperature)
        call gaussian_rand(sigma,random1,random2)
               
        force = dsqrt(2.0d0)*random1*w*delta_t**(-0.5d0)
        acceleration(:,ic) = acceleration(:,ic) + force*e_ij
        acceleration(:,jc) = acceleration(:,jc) - force*e_ij
        
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine dpd_update
!*********************************************************
!*********************************************************
!n_atoms,positions,velocities,acceleration,delta_t,temperature,&
!                        mass,potential_energy,size,rc,g,a,lambda)

!c       Integrator for the Langevin dynamics where the
!c       logic of the BBK integrator is applied.

subroutine dpd_update(n_atoms,positions,velocities,acceleration,delta_t,temperature,&
                potential_energy,size,rc,g,a,lambda,random)
        implicit none
        integer, intent(in) :: n_atoms
        real(8), intent(in) :: delta_t, temperature, size, rc, g, a, lambda
        real(8), intent(inout) :: positions(3, n_atoms), velocities(3, n_atoms), acceleration(3, n_atoms)
        real(8), intent(inout) :: potential_energy, random
        real(8) :: v1(3, n_atoms), a2(3, n_atoms)
        integer :: i, l 

        do i = 1, n_atoms
                do l = 1, 3
                        positions(l,i) = positions(l,i) + velocities(l,i)*delta_t&
                               + 0.5d0*acceleration(l,i)*delta_t**2
                        v1(l,i) = velocities(l,i) + acceleration(l,i)*lambda*delta_t
                end do
        end do

        positions(:,:) = positions(:,:) - size*dnint(positions(:,:)/size)

        call forces(n_atoms,positions,v1,size,a2,rc,temperature,g,a,potential_energy,delta_t,random)
      
        do i = 1, n_atoms
                do l = 1, 3
                        velocities(l,i) = velocities(l,i) + 0.5d0*(a2(l,i)+acceleration(l,i))*delta_t
                end do
        end do
end subroutine


!*********************************************************
!*********************************************************
!c              subroutine ekin_calc
!*********************************************************
!*********************************************************

!c      Returns the kinetic energy given the velocities

subroutine calc_kinetic_energy(n_atoms,velocities,kinetic_energy,mass)
        implicit none
        integer, intent(in) :: n_atoms
        real(8), intent(in) :: mass
        real(8), intent(inout) :: velocities(3, n_atoms), kinetic_energy
        integer :: i, l

        kinetic_energy = 0      
      
        do i = 1, n_atoms
                do l = 1, 3
                        kinetic_energy = kinetic_energy + velocities(l,i)**2
                end do
        end do

        kinetic_energy = 0.5d0*kinetic_energy*mass
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine write_e_t
!*********************************************************
!*********************************************************
!c       Subroutine to write the data obtained from the
!c       simulation.

subroutine write_e_t(i,potential_energy,kinetic_energy,output_energy,output_temperature,nf)
        implicit none
        integer, intent(in) :: i, nf
        real(8), intent(inout) :: potential_energy, kinetic_energy
        character(20), intent(in) :: output_energy, output_temperature
        real(8) :: total_energy, temperature

        open(10, file = output_energy)
        open(20, file = output_temperature)
        
        total_energy = potential_energy + kinetic_energy        
        temperature = 2.0d0*kinetic_energy/nf

        write(10, *) i, potential_energy, kinetic_energy, total_energy
        write(20, *) i, temperature
end subroutine

!*********************************************************
!*********************************************************
!c              subroutine gaussian_rand
!*********************************************************
!*********************************************************
!c     Returns 2 random numbers that follow a Gaussian
!c     distribution with a standard deviation defined.

subroutine gaussian_rand(sigma,z0,z1)
        implicit none
        real(8), intent(inout) :: sigma, z0, z1
        real :: r1279
        real(8) :: pi, u1, u2
      
        pi = 4.0d0*atan(1.0d0)

        u1 = r1279()
        u2 = r1279()
      
        z0 = sigma*dsqrt(-2*log(u1))*cos(2*pi*u2)
        z1 = sigma*dsqrt(-2*log(u1))*sin(2*pi*u2)
      
end subroutine
