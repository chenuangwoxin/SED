! PROGRAM: calculate_SED_mpi_memfix
!
!
! this program read the velocity file on txt format, and calculate the phonon spectral energy density (SED)
!
! The corresponding lammps in file should write in the following format:
! dump dump_velocity all custom 10 MgOv.dat id type vx vy vz
! dump_modify dump_velocity sort id
! dump_modify header no
!
!****************************************************************************

program calculate_SED_mpi_memfix

    use mpi
    implicit none

    include '/public1/home/jingchao/fftw/1/include/fftw3.f'

    !> Variable declarations
    integer :: i, j, k, xx, i_uc_atom,i_in_piece
    integer :: Na_uc, Na_tot, Nt, Ns, Ns_tot, N_cell
    integer :: Nq_total, Nq_local
    integer :: n_sample, n_interval, i_sample, n_omega, n1, n2
    integer :: ic1, ic2, crate, ierr
    integer(kind=8) :: plan
    integer :: steps_to_skip, steps_to_read, step_start_global
    integer :: i_global
    integer, allocatable :: Ind_a(:),  num_cell(:)

    !> MPI related variables
    integer :: my_id, num_procs, root_proc
    integer, allocatable :: sendcounts(:), displs(:)

    !> Memory-Fix related variables
    integer :: npieces, i_piece, Ns_piece

    double precision :: pi, T0, a0, V0, dt
    double precision, allocatable :: mass_atom(:)
    double precision, allocatable :: pos0(:,:), q_all(:,:), q_local(:,:)
    ! MOD: vel is now a smaller buffer for one piece of data
    double precision, allocatable :: vel_piece(:,:,:)

    double complex, allocatable :: vel_a(:,:,:,:)

    double precision, allocatable :: omega(:), sed_omega_local(:,:), dispersion(:,:)
    double complex, allocatable :: fft_in(:), fft_temp_series(:), sed_temp(:)

    call MPI_INIT(ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, num_procs, ierr)
    root_proc = 0

    call SYSTEM_CLOCK(ic1, crate)
    if (my_id == root_proc) then
        write(*,*) 'Calculating Phonon SED (MPI Version, Memory-Optimized)...'
        write(*,*) 'Running on', num_procs, 'processors.'
    endif

    !> Parameters
    pi = acos(-1.0d0)
    T0 = 300.0d0
    a0 = 4.23718222d-10
    dt = 0.0005d0   !ps
    Nt = 200000     !total steps
    Ns = 10         !steps per sample
    Ns_tot = Nt/Ns + 1

    !> Memory-Fix: Define how many chunks to split the data into
    npieces = 20  ! Increase this number if memory is still an issue
    Ns_piece = (Ns_tot + npieces - 1) / npieces ! Ceiling division for chunk size
    if (my_id == root_proc) then
        write(*,*) 'Total steps:', Ns_tot, ', processing in', npieces, 'chunks of size ~', Ns_piece
    endif


    !> All processes read position and mass data
    open(unit=12, file='periodicity.dat', status='old')
    read(12, *) Na_tot
    close(12)

    allocate(Ind_a(Na_tot), num_cell(Na_tot), pos0(3,Na_tot), mass_atom(Na_tot))

    open(unit=12, file='periodicity.dat', status='old')
    read(12, *)
    do i = 1, Na_tot
        read(12, *) pos0(:,i), num_cell(i), mass_atom(i)
    enddo
    close(12)
    Na_uc = maxval(num_cell)
    N_cell = Na_tot / Na_uc
    if (my_id == root_proc) then
        write(*,*) 'total number of atoms:', Na_tot
        write(*,*) 'Number of unit cells:', N_cell
        write(*,*) 'atoms in a unit cell:', Na_uc
        write(*,*) 'Finished reading periodicity.dat'
    endif

    !> Root process reads and distributes k-points
    if (my_id == root_proc) then
        open(unit=13, file='Kpoints.dat', status='old')
        read(13, *) Nq_total
        allocate(q_all(3, Nq_total))
        rewind(13); read(13, *)
        do i = 1, Nq_total
            read(13, *) q_all(:,i)
        enddo
        close(13)
    endif
    call MPI_BCAST(Nq_total, 1, MPI_INTEGER, root_proc, MPI_COMM_WORLD, ierr)

    allocate(sendcounts(num_procs), displs(num_procs))
    do i = 0, num_procs - 1
        sendcounts(i+1) = (Nq_total / num_procs)
        if (i < mod(Nq_total, num_procs)) sendcounts(i+1) = sendcounts(i+1) + 1
    enddo
    displs(1) = 0
    do i = 2, num_procs
        displs(i) = displs(i-1) + sendcounts(i-1)
    enddo
    Nq_local = sendcounts(my_id + 1)

    allocate(q_local(3, Nq_local))
    if (my_id /= root_proc) allocate(q_all(3,0))

    do i=1,3
        call MPI_SCATTERV(q_all(i,:), sendcounts, displs, MPI_DOUBLE_PRECISION, &
                          q_local(i,:), Nq_local, MPI_DOUBLE_PRECISION, &
                          root_proc, MPI_COMM_WORLD, ierr)
    enddo

    !> Parallel Calculation Section with Memory-Optimized Loop
    allocate(vel_a(3, Na_uc, Ns_tot, Nq_local))
    vel_a = (0.0d0, 0.0d0)

    ! Allocate the smaller, reusable buffer for velocity chunks
    allocate(vel_piece(3, Na_tot, Ns_piece))

    ! --- Outer loop for processing the trajectory file in chunks ---
    do i_piece = 1, npieces
        if (my_id == root_proc) write(*,*) 'Processing piece', i_piece, 'of', npieces, '...'


        steps_to_skip = (i_piece - 1) * Ns_piece
        step_start_global = steps_to_skip + 1

        ! Determine how many steps are in this specific chunk (last chunk might be smaller)
        if (i_piece < npieces) then
            steps_to_read = Ns_piece
        else
            steps_to_read = Ns_tot - steps_to_skip
        endif
        if (steps_to_read <= 0) cycle

        ! Each process reads the required chunk of the velocity file
        call read_lammps_chunk('MgOv.dat', vel_piece, Ind_a, Na_tot, &
                               steps_to_skip, steps_to_read, my_id)

        ! Project the current chunk of velocities onto vel_a
        do k = 1, Nq_local
            do i_in_piece = 1, steps_to_read

                i_global = step_start_global + i_in_piece - 1
                do j = 1, Na_tot
                    i_uc_atom = num_cell(j)
                    vel_a(:, i_uc_atom, i_global, k) = vel_a(:, i_uc_atom, i_global, k) + &
                         vel_piece(:, j, i_in_piece) * &
                         exp(dcmplx(0.0d0, 1.0d0) * (2.0d0 * pi * dot_product(q_local(:,k), pos0(:,j)))) * &
                         sqrt(mass_atom(j))
                enddo
            enddo
        enddo
    enddo ! End of i_piece loop

    deallocate(vel_piece)

    vel_a = vel_a / sqrt(real(N_cell, kind=8))
    if (my_id == root_proc) write(*,*) 'Finished calculating wave-vector dependent velocities.'

    !> FFT Calculation
    n_sample = 20
    n_interval = (Ns_tot - 1) / n_sample
    n_omega = n_interval / 2 + 1

    allocate(sed_omega_local(n_omega, Nq_local))
    allocate(fft_temp_series(Ns_tot), sed_temp(n_interval), fft_in(n_interval))
    sed_omega_local = 0.0d0

    call dfftw_plan_dft_1d(plan, n_interval, fft_in, sed_temp, FFTW_FORWARD, FFTW_ESTIMATE)

    do k = 1, Nq_local
        do i_uc_atom = 1, Na_uc
            do xx = 1, 3
                fft_temp_series(1:Ns_tot) = vel_a(xx, i_uc_atom, 1:Ns_tot, k)
                do i_sample = 1, n_sample
                    n1 = (i_sample-1) * int((Ns_tot-n_interval)/(n_sample-1.0d0)) + 1
                    n2 = n1 + n_interval - 1
                    if (n2 > Ns_tot) cycle
                    fft_in = fft_temp_series(n1:n2)
                    fft_in = fft_in - sum(fft_in) / real(n_interval, kind=8)
                    call dfftw_execute_dft(plan, fft_in, sed_temp)
                    sed_omega_local(1:n_omega,k) = sed_omega_local(1:n_omega,k) + &
                        real(sed_temp(1:n_omega))**2 + aimag(sed_temp(1:n_omega))**2
                enddo
            enddo
        enddo
    enddo
    call dfftw_destroy_plan(plan)

    sed_omega_local = sed_omega_local / real(n_sample, kind=8)
    if (my_id == root_proc) write(*,*) 'Finished FFT calculations.'

    if (my_id == root_proc) then
        allocate(dispersion(n_omega, Nq_total))
    else
        allocate(dispersion(0,0))
    endif

    do i = 1, num_procs
        sendcounts(i) = sendcounts(i) * n_omega
        displs(i) = displs(i) * n_omega
    enddo

    call MPI_GATHERV(sed_omega_local, Nq_local * n_omega, MPI_DOUBLE_PRECISION, &
                     dispersion, sendcounts, displs, MPI_DOUBLE_PRECISION, &
                     root_proc, MPI_COMM_WORLD, ierr)

 if (my_id == root_proc) then
        allocate(omega(n_omega))
        do i = 1, n_omega
            omega(i) = dble(i-1) / (dble(n_interval) * dt * dble(Ns))
        enddo

        open(unit=23, file='dispersion_SED_mpi.dat', status='replace')
        do k = 1, Nq_total
            do i = 1, n_omega
                write(23,'(3E18.8)') q_all(1,k), omega(i), dispersion(i,k)
            enddo
        enddo
        close(23)
        deallocate(omega)
    endif

    call SYSTEM_CLOCK(ic2, crate)
    if (my_id == root_proc) then
        write(*,*) 'Calculation finished. Results written to dispersion_SED_mpi.dat'
        call time_convert(real(ic2-ic1)/real(crate))
    endif

    call MPI_FINALIZE(ierr)

    deallocate(Ind_a, num_cell, pos0, mass_atom, q_local, q_all, vel_a)
    deallocate(sed_omega_local, fft_temp_series, sed_temp, fft_in)
    deallocate(sendcounts, displs)
    if(allocated(dispersion)) deallocate(dispersion)

contains

    !> MODIFIED SUBROUTINE to read only a specific chunk of the file
    subroutine read_lammps_chunk(filename, position_chunk, atom_id, n_atoms, &
                                 offset_steps, num_steps_to_read, rank)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: n_atoms, offset_steps, num_steps_to_read, rank
        integer, intent(out) :: atom_id(n_atoms)
        double precision, intent(out) :: position_chunk(3, n_atoms, num_steps_to_read)

        integer :: file_unit, i_step, i_atom, type_id, ierr_stat
        character(len=256) :: line_buffer

        ! Each process opens the file to read its chunk independently
        open(newunit=file_unit, file=filename, status='old', action='read')

        ! Skip the offset lines
        ! Each step has n_atoms lines
        do i_step = 1, offset_steps * n_atoms
            read(file_unit, *, iostat=ierr_stat)
            if (ierr_stat /= 0) exit
        enddo

        ! Now, read the required number of steps into the buffer
        do i_step = 1, num_steps_to_read
            do i_atom = 1, n_atoms
                read(file_unit, *, iostat=ierr_stat) atom_id(i_atom), type_id, &
                                                     position_chunk(1:3, i_atom, i_step)
                if (ierr_stat /= 0) then
                    if (rank == 0) then
                        write(*,*) 'ERROR: Reading velocity file at global step approx.', &
                                   offset_steps + i_step, 'atom:', i_atom
                    endif
                    goto 100 ! Exit loop if end of file or error
                endif
            enddo
        enddo
100     continue

        close(file_unit)
    end subroutine

    subroutine time_convert(time_in)
        implicit none
        real, intent(in) :: time_in
        integer :: hours, minutes
        real :: seconds

        hours = int(time_in / 3600.0d0)
        minutes = int(mod(time_in, 3600.0d0) / 60.0d0)
        seconds = mod(time_in, 60.0d0)

        write(*,*) 'Total calculation time: ',hours,' hours, ',minutes,' minutes, ',seconds,' seconds'
    end subroutine

end program calculate_SED_mpi_memfix
