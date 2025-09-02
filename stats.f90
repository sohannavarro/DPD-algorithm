program compute_stats
    implicit none
    integer :: i, n_lines, n_configurations, m, io, seed
    real(8), allocatable :: potential(:), kinetic(:), total(:), temp(:)
    real(8) :: mean_pot, mean_kin, mean_tot, mean_temp
    real(8) :: std_pot, std_kin, std_tot, std_temp
    real(8) :: delta_t, rho, temperature, g, rc, a, lambda, mass
    character(100) :: line, output_file
    character(30) :: char_dt, char_lambda
    
    call read_input_var(n_configurations, delta_t, m, rho,&
        temperature, g, rc, mass, a, lambda, seed)
    
    write(char_dt,'(F6.4)') delta_t
    write(char_lambda,'(F6.4)') lambda
    
    allocate(potential(n_configurations), kinetic(n_configurations), total(n_configurations), temp(n_configurations))

    ! Initialize counters
    n_lines = 0
    potential = 0.0d0
    kinetic = 0.0d0
    total = 0.0d0
    temp = 0.0d0

    ! Read energies.dat
    open(10, file='energies.dat', status='old', action='read')
    do i = 1, n_configurations
        read(10, *, iostat=io) line  ! Skip step index (first column)
        if (io /= 0) exit
        backspace(10)  ! Rewind to re-read the line properly
        read(10, *, iostat=io) line, potential(i), kinetic(i), total(i)
        if (io /= 0) exit
        n_lines = n_lines + 1
    end do
    close(10)

    ! Read temperatures.dat
    open(20, file='temperatures.dat', status='old', action='read')
    do i = 1, n_lines
        read(20, *, iostat=io) line, temp(i)
        if (io /= 0) exit
    end do
    close(20)

    ! Compute means
    mean_pot = sum(potential(1:n_lines)) / n_lines
    mean_kin = sum(kinetic(1:n_lines)) / n_lines
    mean_tot = sum(total(1:n_lines)) / n_lines
    mean_temp = sum(temp(1:n_lines)) / n_lines

    ! Compute standard deviations
    std_pot = sqrt(sum((potential(1:n_lines) - mean_pot)**2) / n_lines)
    std_kin = sqrt(sum((kinetic(1:n_lines) - mean_kin)**2) / n_lines)
    std_tot = sqrt(sum((total(1:n_lines) - mean_tot)**2) / n_lines)
    std_temp = sqrt(sum((temp(1:n_lines) - mean_temp)**2) / n_lines)
    
        output_file = 'statistics_l' // trim(adjustl(char_lambda)) // '_dt'&
                // trim(adjustl(char_dt)) // '.dat'

    open(5, file = output_file)    
    write(5, *) 'PE     std_PE          KE      std_KE          PE      std_PE          T       std_T'
    write(5, *) mean_pot, std_pot, mean_kin, std_kin, mean_tot, std_tot, mean_temp, std_temp   
    close(5)

    ! Print results
    print *, '=== Statistics ==='
    print *, 'Number of samples: ', n_lines
    print *, '--- Potential Energy ---'
    print *, 'Mean: ', mean_pot, ' Std Dev: ', std_pot
    print *, '--- Kinetic Energy ---'
    print *, 'Mean: ', mean_kin, ' Std Dev: ', std_kin
    print *, '--- Total Energy ---'
    print *, 'Mean: ', mean_tot, ' Std Dev: ', std_tot
    print *, '--- Temperature ---'
    print *, 'Mean: ', mean_temp, ' Std Dev: ', std_temp

end program compute_stats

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

