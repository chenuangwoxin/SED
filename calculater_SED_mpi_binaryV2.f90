!yangyu's workstation
!mpif90 -o vdos_mpi calculater_vdos_mpi.f90 /home/yangyu/Data/zhongwei/fftw/lib/libfftw3.a

program main
    use mpi
    
    include '/public1/home/jingchao/fftw/1/include/fftw3.f'
    
    integer i,j,k,m,xx
    integer Ln,Ln2,num,num_cell,i_v,n_omega,npieces                      !settings
    integer n_sample,n_interval,nbins,nlest,recvcount
    double precision,allocatable:: q_number(:),q_core(:),mass_atom(:)
    double precision,allocatable:: cell_position(:,:),sed_omega(:,:),q_position(:,:),vx_id(:),vy_id(:),vz_id(:),dispersion(:,:),sed0(:)
    double complex::  temp1,temp2
    double complex,allocatable::  sed(:),q(:),q0(:),q_all(:,:,:,:)
    double precision,allocatable:: eigenvector(:,:,:,:),phonon(:,:)
    real, parameter :: pi=3.1415926,mass=1.66054e-27,Atom=1.0e-10,pstos=1.0e-12,ev2J=1.60218e-19
    character tmp
    integer	status(MPI_STATUS_SIZE)
    integer(kind=MPI_OFFSET_KIND)	offset
    integer  fh
    integer,allocatable:: sendcount(:),displs(:)
    
    integer ierr,my_id,num_procs,root_proc,filetype
    integer :: plan
    
    !----------------------------------------------------------------
     
    integer :: tx
    character( Len = 85 ) :: cStr
    
    call CPU_TIME(time0)
        
    root_proc=0
        
    call MPI_INIT(ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD,my_id,ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD,num_procs,ierr)
    
    !-----------------------all nodes setting------------------------
    
    open(1,file='parameters.dat')
    read(1,*)
    read(1,*) dt,Ln
    read(1,*)
    read(1,*) n_sample,rate
    close(1)
    
    n_interval=int(Ln*rate)
    n_omega=int(n_interval/2.0)
    
    npieces=10  !default
    Ln2=int(Ln/npieces)
    nsmoth=10
    
    !----------------------parallel message sending------------------
    
    allocate(sendcount(num_procs))
    allocate(displs(num_procs)) 
    
    open(1,file='Kpoints.dat')
    read(1,*) n_k
    allocate(q_position(3,n_k))
    q_position=0.0
    do i=1,n_k
        read(1,*) q_position(:,i)
    enddo
    close(1)
    
    nbins=n_k/num_procs
    nlest=mod(n_k,num_procs)
    
    do i=1,num_procs	
    
        if(i>nlest) then		
            sendcount(i)=nbins
        else
            sendcount(i)=nbins+1
        endif
    
    enddo
     
    displs(1)=0
    do i=2,num_procs	 
         displs(i)=displs(i-1)+sendcount(i-1)
         displs(i)=displs(i)
    enddo
    
    do i=1,num_procs
        
        if(my_id==(i-1)) then
            allocate(q_core(sendcount(i)))
            recvcount=sendcount(i)
        endif
    enddo
    
    !--------------------------read position--------------------------
    
    open(1,file='periodicity3.dat')
    read(1,*) num
    allocate(cell_position(num,4))
    allocate(mass_atom(num))
    do i=1,num   
        read(1,*) cell_position(i,:),mass_atom(i)
    end do
    close(1)
         
    allocate(dispersion(n_omega,n_k))
     
    !-----------------------------------------------------------------
    
    if (my_id==root_proc) then
    
        !-----------------------------------------------------------------------
     
        allocate(q_number(n_k))
        do i=1,n_k
            q_number(i)=float(i)
        enddo
    
        write(*,*) '------------------------------------------------------------'
        write(*,*) '------------Spectral Energy Density for phonons-------------'
        write(*,*) '---------------------By Zhongwei Zhang----------------------'
        write(*,*) '---------------Email: zhongwei@tongji.edu.cn----------------'
        write(*,*) '-------------------Date: May. 21th 2023---------------------'
        write(*,*) '------------------------Version 2---------------------------'
        write(*,*) ' '
    
        write(*,*) "------------------------------------------------------------"
        !write(*,*) 'The atom number in primitive cell:',num_cell
        write(*,*) 'Number of atoms in MD simulation:',num
        write(*,*) 'Number of steps in MD simulation:',Ln
        write(*,*) "*******************"
        write(*,*) 'Timestep in MD simulation:',dt,'ps'
        write(*,*) 'Number of averaging samples in SED:',n_sample
        write(*,*) "*******************"
        write(*,*) 'Number of frequencies in SED:',n_omega
        write(*,*) 'Number of wavevectors in SED:',n_k
        write(*,*) "*******************"
        write(*,*) 'Number of cpus: ',num_procs
        write(*,*) 'Number of block:',npieces
        write(*,*) "-------------------------------------------------------------"
        write(*,*) ' '
        write(*,*) "------------------The projection is begin:"
    
    endif
    
    ! Distribute the matrix A into different processes and store in the local matrix A1
    
    call MPI_SCATTERV(q_number(:),sendcount,displs,MPI_DOUBLE_PRECISION,q_core(:),recvcount,MPI_DOUBLE_PRECISION,&
                        root_proc,MPI_COMM_WORLD,ierr)
    
    !--------------------------calculation module---------------------------------------
    
    num_cell=int(maxval(cell_position(:,4)))
    ncell=int(num/num_cell)
    
    allocate(q_all(sendcount(my_id+1),3,num_cell,Ln))
    q_all=cmplx(0.0d0,0.0d0)
    
    allocate(vx_id(num*Ln2))
    allocate(vy_id(num*Ln2))
    allocate(vz_id(num*Ln2))
    
    if (my_id==root_proc) then
        write(*,*) ' mpirun reading and calculating ..'
        write(*,*) ' Reading velocity and projecting by blocks ..'
    endif
    
    do ipiece=1,npieces
    
            if(my_id==root_proc) then
               write(*,'(A24,2I7)') ' In calculating block',ipiece,npieces
            endif
    
            call MPI_Barrier(MPI_COMM_WORLD,IERROR)
            offset=num*Ln2*(ipiece-1)*8
            call MPI_File_open(MPI_COMM_WORLD,'vx.bin',MPI_MODE_RDONLY,MPI_INFO_NULL,fh,ierr)
            call MPI_File_read_at_all(fh,offset,vx_id,num*Ln2, MPI_DOUBLE_PRECISION, status,ierror)
            call MPI_File_close(fh, ierror)
    
            call MPI_File_open(MPI_COMM_WORLD,'vy.bin',MPI_MODE_RDONLY,MPI_INFO_NULL,fh,ierr)
            call MPI_File_read_at_all(fh,offset,vy_id,num*Ln2, MPI_DOUBLE_PRECISION, status,ierror)
            call MPI_File_close(fh, ierror)
    
            call MPI_File_open(MPI_COMM_WORLD,'vz.bin',MPI_MODE_RDONLY,MPI_INFO_NULL,fh,ierr)
            call MPI_File_read_at_all(fh,offset,vz_id,num*Ln2, MPI_DOUBLE_PRECISION, status,ierror)
            call MPI_File_close(fh, ierror)
     
            do i=1,sendcount(my_id+1)
    
                do i_cell=1,num_cell                    !atoms in unit cell  3
                    do i_step=1, Ln2                    ! time step   2
                        do j_cell=1, ncell				! number of unit cell 1
    
                                j_num=i_cell+(j_cell-1)*num_cell
                                temp1=cmplx(0.0d0,q_position(1,int(q_core(i)))*cell_position(j_num,1)+q_position(2,int(q_core(i)))*cell_position(j_num,2)+q_position(3,int(q_core(i)))*cell_position(j_num,3))
                                temp2=exp(2.0*pi*temp1)*sqrt(mass_atom(j_num))
                                q_all(i,1,i_cell,(ipiece-1)*Ln2+i_step)=q_all(i,1,i_cell,(ipiece-1)*Ln2+i_step)+vx_id(j_num+(i_step-1)*num)*temp2     !*conjg(eigenvector(i_v,i_f,i_num,xx))
                                q_all(i,2,i_cell,(ipiece-1)*Ln2+i_step)=q_all(i,2,i_cell,(ipiece-1)*Ln2+i_step)+vy_id(j_num+(i_step-1)*num)*temp2     !*conjg(eigenvector(i_v,i_f,i_num,xx))
                                q_all(i,3,i_cell,(ipiece-1)*Ln2+i_step)=q_all(i,3,i_cell,(ipiece-1)*Ln2+i_step)+vz_id(j_num+(i_step-1)*num)*temp2     !*conjg(eigenvector(i_v,i_f,i_num,xx))
                        
                        enddo					      ! 1
                    end do                            ! 2
                 enddo                                ! 3
            enddo
    
            call MPI_Barrier(MPI_COMM_WORLD,IERROR)
    
    enddo
    
    deallocate(vx_id)
    deallocate(vy_id)
    deallocate(vz_id)
    
    !-------------------------------------------------------------------------
    
    if(my_id==root_proc) then
        write(*,*) "-------------------------------------------------------------"
        write(*,*) ' '
        write(*,*) "------------------The fftw calculation is begin:"
    endif
    
    allocate(sed_omega(n_omega,sendcount(my_id+1)))
    sed_omega=cmplx(0.0d0,0.0d0)
    
    allocate(q(Ln))
    allocate(q0(n_interval))
    allocate(sed(n_interval))
    !allocate(sed0(n_interval))
    
    q_all=q_all/sqrt(float(num/num_cell))
    
    do i=1,sendcount(my_id+1)
      do xx=1,3                             !direction
        do i_cell=1,num_cell
     
            q(:)=q_all(i,xx,i_cell,:)
            
            do i_sample=1,n_sample
        
                n1=(i_sample-1)*int((Ln-n_interval)/(n_sample-1))+1
                n2=(i_sample-1)*int((Ln-n_interval)/(n_sample-1))+n_interval
    !-----------------------fftw--------------------------------
    
                sed(:)=cmplx(0.0d0,0.0d0)
                q0(:)=q(n1:n2)
    
                q0(:)=q0(:)-sum(q0(:))/float(n_interval)
                call dfftw_plan_dft_1d(plan,n_interval,q0,sed,FFTW_FORWARD,FFTW_ESTIMATE)
                call dfftw_execute_dft(plan,q0,sed)
                call dfftw_destroy_plan(plan)
                
                sed_omega(:,i)=sed_omega(:,i)+real(sed(1:n_omega))**2+imag(sed(1:n_omega))**2
                
            enddo
         enddo
        enddo !direction
    
    enddo !wavevector
    
    sed_omega=sed_omega*mass*(Atom/pstos)**2*dt*pstos/float(n_sample)
    
    call MPI_Barrier(MPI_COMM_WORLD,IERROR)
    !------------------------------------------------------------------------- 
    
    call MPI_GATHERV(sed_omega,n_omega*recvcount,MPI_DOUBLE_PRECISION,dispersion,n_omega*sendcount,n_omega*displs,MPI_DOUBLE_PRECISION,&
                        root_proc,MPI_COMM_WORLD,ierr)
    
    if(my_id==root_proc) then
    
    open(1,file='dispersion_SED_primitive.dat')
    
    do i=1,n_k
        do k=1,n_omega
    
            write(1,'(3E15.7)') q_position(1,i),1.0/dt/float(n_interval)*float(k),dispersion(k,i)
        
        enddo
    enddo
     
    close(1)
    
    !------------------------------------------------------------------------
    write(*,*) 
    write(*,*) '------------------------------------------------------------'
    write(*,*)
    write(*,*) "Work is well done!"
    
    endif
    
    call MPI_FINALIZE(ierr)
    
    call CPU_TIME(time2)
    
    if(my_id==root_proc) then
    
    !------------------------------------------------------------------------
    write(*,*)
    write(*,*) "The total used CPU tome is:", time2-time0,'s'
    write(*,*)
    !------------------------------------------------------------------------
    
    endif
    
    end program
    