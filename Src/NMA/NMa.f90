!GNU GENERAL PUBLIC LICENSE
!                      Version 3, 29 June 2007

!Copyright (C) 2007 Free Software Foundation, Inc. <https://fsf.org/>
!Everyone is permitted to copy and distribute verbatim copies
!of this license document, but changing it is not allowed.

!-----to calculate and write the modal velocity from a parallel running code

program main

use mpi
use, intrinsic :: iso_c_binding, only: C_INTPTR_T
implicit none
include 'fftw3.f'

integer:: i,j,k,m,n,i_sample,n_sample,x
integer:: Ln,Ln2,n_omega,n_calculation,n_interval,i_step,n1,n2
integer:: num,num_cell,j_num,num1,num_cell1
integer:: n_k,n_k1,n_f
integer:: nbins,nlest,recvcount,npieces,ipiece,n_this
double precision,allocatable:: wavevector(:,:)
double precision,allocatable:: cell_position(:,:),ve_x(:,:),ve_y(:,:),ve_z(:,:)
double precision,allocatable:: sed_omega(:),sed(:),omega(:),DOS(:)
double precision:: eigen(2),para,dt,time0,time1
double complex::  temp1,temp2
double complex,allocatable:: eigenvector(:,:,:,:),q(:,:),q0(:),q1(:)
double precision, parameter :: pi=3.141592653589793d0
character::  calcul_mode
integer(kind=MPI_OFFSET_KIND)	offset
integer :: first_mode, handles(3)
character(len=6), parameter :: velocity_files(3) = ['vx.bin','vy.bin','vz.bin']
complex(kind=kind(0.0d0)), allocatable :: coeff(:,:)
double precision, allocatable :: sqrt_mass(:)
character(len=10) :: file_id
character(len=50) :: file_name
character char0
character*1 NMAw_cw,SED_cw,DOS_cw         ! The control characters to calculate (c) and write (w) properties

CHARACTER(256) :: folder_path
LOGICAL :: folder_exists

integer ierr,myid,numprocs,root_proc
integer(C_INTPTR_T) :: plan

!----------------------------------------------------------------

call CPU_TIME(time0)
    
root_proc=0
    
call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD,numprocs,ierr)
 
if(myid==root_proc)then
    
    write(*,*) '------------------------------------------------------------------------'
    write(*,*) '----------***----******---***---*******---*******--********-------------'
    write(*,*) '-----------***---******---***--***---**--***---**-----**----------------'
    write(*,*) '-----------***--***-***--***---********--********-----**----------------'
    write(*,*) '------------***-***--***-***---***-------***----------**----------------'
    write(*,*) '------------*******--******----***-------***----------**----------------'
    write(*,*) '------------*******--******----**--------**-----------**---V.3.1--------'
    write(*,*) '------------------------------------------------------------------------'
    write(*,*) '----------The NMA module for modal calculations in WPPT package---------'
    write(*,*) '---------------------------By Zhongwei Zhang----------------------------'
    write(*,*) '---------------------Email: zhongwei@tongji.edu.cn----------------------'
    write(*,*) '---------------------------Date: Dec. 20 2023---------------------------'
    write(*,*) '------------------------------------------------------------------------'
    
endif

!-----------------------all nodes setting------------------------

folder_path = './CONTROL.WPPT'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(folder_exists) THEN
        
    open(1,file='CONTROL.WPPT')
    do i=1,3
    read(1,*)
    enddo
    read(1,*) char0,num_cell
    read(1,*) char0,n_k
    do i=1,2
    read(1,*)
    enddo
    read(1,*) char0,calcul_mode
    close(1)

ELSE

    if(myid==root_proc)then
        write(*,*)"ERROR: The file of CONTROL does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop

END IF

!----------------------parallel message setting and sending------------------

n_f=3*num_cell
n_calculation=n_k*n_f

nbins=n_calculation/numprocs
nlest=mod(n_calculation,numprocs)

recvcount=nbins
if(myid<nlest) recvcount=recvcount+1
first_mode=myid*nbins+min(myid,nlest)+1

!------------------------make choice and goto calculation blocks----------------

if(calcul_mode=='T') then

    !goto temporal_coh
    if(myid==root_proc) then
    write(*,*) '********Temporal normal mode projection is set to be performed**********'
    write(*,*) '------------------------------------------------------------------------'
    endif
    goto 100

elseif(calcul_mode=='S') then

    !goto spatial_coh
    if(myid==root_proc) then
    write(*,*) '*********Spatial normal mode projection is set to be performed**********'
    write(*,*) '------------------------------------------------------------------------'
    endif
    goto 200

else

    if(myid==root_proc) then
    write(*,*)"ERROR: Made a bad choice..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop

endif

!--------------------------------- calculation block-I ----------------------------

100 continue

open(1,file='CONTROL.WPPT')
read(1,*)
read(1,*) char0,Ln
read(1,*) char0,num
do i=1,5
read(1,*)
enddo
read(1,*) char0,dt

read(1,*) char0,NMAw_cw
read(1,*) char0,SED_cw
read(1,*) char0,DOS_cw
read(1,*) char0,n_sample
close(1)

!----------------------------------files checking-------------------------------

folder_path = './periodicity.dat'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(folder_exists) THEN
    open(1,file='periodicity.dat')
    read(1,*) num1

    if(num1.ne.num) then
    if(myid==root_proc) then
    write(*,*)"ERROR: The number of atoms is inconsistent between CONTROL and periodicity.dat..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
    endif
    close(1)
ELSE
    if(myid==root_proc) then
    write(*,*)"ERROR: The file of periodicity.dat does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

open(1,file='periodicity.dat')
read(1,*)
num_cell1=1
do i=1,num
read(1,*) para,para,para,para
if(para>num_cell1) then
num_cell1=int(para)
endif
enddo
close(1)
if(num_cell1.ne.num_cell) then
    if(myid==root_proc) then
    write(*,*)"ERROR: The number of atoms in primitive cell atoms inconsistent..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
endif

folder_path = './Eigenvector.dat'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(.NOT. folder_exists) THEN
    if(myid==root_proc) then
    write(*,*)"ERROR: The file of Eigenvector.dat does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

folder_path = './Kpoints.dat'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(folder_exists) THEN
    open(1,file='Kpoints.dat')
    read(1,*) n_k1

    if(n_k1.ne.n_k) then
    if(myid==root_proc) then
    write(*,*)"ERROR: The number of Kpoints is inconsistent between CONTROL and Kpoints.dat..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
    endif
    close(1)
ELSE
    if(myid==root_proc) then
    write(*,*)"ERROR: The file of Kpoints.dat does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

folder_path = './vx.bin'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
IF(folder_exists) INQUIRE(FILE='./vy.bin', EXIST=folder_exists)
IF(folder_exists) INQUIRE(FILE='./vz.bin', EXIST=folder_exists)
 
IF(.NOT. folder_exists) THEN
    if(myid==root_proc) then
    write(*,*)"ERROR: The files of v*.bin do not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

if(myid==root_proc) then

    folder_path = './NMAt'
    INQUIRE(FILE=folder_path, EXIST=folder_exists)
     
    IF (folder_exists) THEN
        call system("rm -fr NMAt/*")
    ELSE
        call system("mkdir NMAt")
    END IF
 
    if(NMAw_cw=='T') then

        folder_path = './NMAw'
        INQUIRE(FILE=folder_path, EXIST=folder_exists)
         
        IF (folder_exists) THEN
            call system("rm -fr NMAw/*")
        ELSE
            call system("mkdir NMAw")
        END IF

    endif

    if(SED_cw=='T') then

        folder_path = './SED'
        INQUIRE(FILE=folder_path, EXIST=folder_exists)
         
        IF (folder_exists) THEN
            call system("rm -fr SED/*")
        ELSE
            call system("mkdir SED")
        END IF

    endif

    if(DOS_cw=='T') then

        folder_path = './DOS'
        INQUIRE(FILE=folder_path, EXIST=folder_exists)
         
        IF (folder_exists) THEN
            call system("rm -fr DOS/*")
        ELSE
            call system("mkdir DOS")
        END IF

    endif
    write(*,*) ''
    write(*,*) "######## I. Files checked!"
    write(*,*) " "
    write(*,*) '------------------------------------------------------------------------'

endif

call MPI_Barrier(MPI_COMM_WORLD,ierr)

npieces=int(Ln/int(huge(i)/num)*10+1)
if(npieces<10) then
    npieces=10  !default
endif
Ln2=Ln/npieces
if(mod(Ln,npieces)/=0) Ln2=Ln2+1
npieces=(Ln-1)/Ln2+1

if(myid==root_proc)then
    write(*,*) " "
    write(*,*) 'Number of cpus: ',numprocs
    write(*,*) 'Number of block:',npieces
endif

!---------------------------------files reading-------------------------------

open(1,file='periodicity.dat')
read(1,*)
allocate(cell_position(num,5))           ! See the format in manual
do i=1,num
    read(1,*) cell_position(i,:)
end do
close(1)
allocate(sqrt_mass(num),coeff(num,3))
sqrt_mass=sqrt(cell_position(:,5))

n_f=num_cell*3
allocate(eigenvector(n_k,n_f,num_cell,3))
open(1,file='Eigenvector.dat')
do i=1,n_k
    do j=1,n_f
        do k=1,num_cell
            do x=1,3
                read(1,*) eigen(:)
                eigenvector(i,j,k,x)=cmplx(eigen(1),-eigen(2),kind=kind(0.0d0))
            enddo
        enddo
    enddo
enddo
close(1)
 
open(1,file='Kpoints.dat')
read(1,*)
allocate(wavevector(3,n_k))
wavevector=0.0
do i=1,n_k
    read(1,*) wavevector(:,i)
enddo
close(1)
 
if (myid==root_proc) then
  
    write(*,*) ' '
    write(*,*) 'The atoms in MD inputs:',num,'; in primitive cell:',num_cell,'.'
    write(*,*) 'The nstep,timestep:',Ln,',',dt,'ps.'
    write(*,'(A20,3I5,A3)') 'The supercell size:', &
    int(maxval(cell_position(:,1))), &
    int(maxval(cell_position(:,2))), &
    int(maxval(cell_position(:,3))), '.'
    write(*,*) 'Wavevector number:',n_k,'; branch number:',n_f,'.'
    write(*,*) ' '
    write(*,*) "######## II. Pre-prepared files have been successfully read"
    write(*,*) "########       and settings are configured!"
    write(*,*) " "
    write(*,*) '------------------------------------------------------------------------'
    write(*,*) " "
endif

call MPI_Barrier(MPI_COMM_WORLD,ierr)
!------------------------------------------------------------------

if (myid==root_proc) then
    write(*,*) "######## III. The calculation is beginning..."
endif

allocate(ve_x(num,Ln2))
allocate(ve_y(num,Ln2))
allocate(ve_z(num,Ln2))
 
allocate(q(recvcount,Ln))
q=0.0d0
 
do x=1,3
    call open_velocity(velocity_files(x),handles(x))
enddo

do ipiece=1,npieces
        n_this=min(Ln2,Ln-(ipiece-1)*Ln2)
        if(myid==root_proc) then
           write(*,'(A31,2I7)') '          In calculating block',ipiece,npieces
        endif

        call MPI_Barrier(MPI_COMM_WORLD,IERR)
        offset = int(num,kind=MPI_OFFSET_KIND) * int(Ln2,kind=MPI_OFFSET_KIND) * (ipiece-1) * 8_MPI_OFFSET_KIND
        call read_velocity(handles(1),ve_x,offset)
        call read_velocity(handles(2),ve_y,offset)
        call read_velocity(handles(3),ve_z,offset)

        do i=1,recvcount
 
            m=(first_mode+i-2)/n_f+1
            n=mod(first_mode+i-2,n_f)+1

            do j_num=1,num
                k=int(cell_position(j_num,4))
                temp1=cmplx(0.0d0,sum(wavevector(:,m)*cell_position(j_num,1:3)),kind=kind(0.0d0))
                temp2=exp(2.0d0*pi*temp1)*sqrt_mass(j_num)
                coeff(j_num,:)=eigenvector(m,n,k,:)*temp2
            enddo

            do i_step=1, n_this				  ! time step
                q(i,(ipiece-1)*Ln2+i_step)=sum(coeff(:,1)*ve_x(:,i_step) &
                    +coeff(:,2)*ve_y(:,i_step)+coeff(:,3)*ve_z(:,i_step))
            enddo					                       
        enddo
enddo

do x=1,3
    call MPI_File_close(handles(x),ierr)
enddo
deallocate(coeff,sqrt_mass)

q=q/sqrt(dble(num/num_cell))

deallocate(eigenvector)
deallocate(ve_x)
deallocate(ve_y)
deallocate(ve_z)

do i=1,recvcount
 
    m=(first_mode+i-2)/n_f+1
    n=mod(first_mode+i-2,n_f)+1
        
    write(file_id, '(i0,A1,i0)') m,'_',n
    file_name = 'NMAt/NMAt_' // trim(adjustl(file_id)) // '.dat'
    open(1,file = trim(file_name))

    write(1,*) 't-Modal velocity.'
    write(1,*) 'wavevector:',m,'Branch:',n
    write(1,*) 't_evo     real    imag'
    do i_step=1, Ln
        write(1,*) dble(i_step)*dt,real(q(i,i_step)),aimag(q(i,i_step))
    enddo
  	close(1)

enddo

n_interval=Ln/5.0
n_omega=n_interval/2.0

allocate(q0(n_interval))
allocate(q1(n_interval))
allocate(sed_omega(n_omega))

if(NMAw_cw=='T') then

    call dfftw_plan_dft_1d(plan,n_interval,q0,q1,FFTW_FORWARD,FFTW_ESTIMATE)
    call check(plan/=0, 'FFTW plan creation failed')

    do i=1,recvcount
        sed_omega=0.0d0
        do i_sample=1,n_sample

            n1=1
            if(n_sample>1) n1=(i_sample-1)*int((Ln-n_interval)/(n_sample-1))+1
            n2=n1+n_interval-1

            q0(:)=q(i,n1:n2);q0(:)=q0(:)-sum(q0)/float(n_interval)
            q1=cmplx(0.0d0,0.0d0)
            call dfftw_execute_dft(plan,q0,q1)           
            sed_omega=sed_omega+abs(q1(1:n_omega))**2/float(n_interval)           
        enddo
        sed_omega=sed_omega/n_sample
        m=(first_mode+i-2)/n_f+1
        n=mod(first_mode+i-2,n_f)+1
            
        write(file_id, '(i0,A1,i0)') m,'_',n

        file_name = 'NMAw/NMAw_' // trim(adjustl(file_id)) // '.dat'
        open(1,file = trim(file_name))

        write(1,*) 'SED for each mode can used for lifetime calculation'
        write(1,*) 'wavevector:',m,'Branch:',n
        write(1,*) 'omega     SED'
        do i_step=1, n_omega
            write(1,*) 1.0/dt/float(n_interval)*float(i_step-1),sed_omega(i_step)
        enddo
        close(1)

    enddo

    call dfftw_destroy_plan(plan)

endif
 
call MPI_Barrier(MPI_COMM_WORLD,ierr)
 
deallocate(q)
deallocate(q0)
deallocate(q1)
 
if(myid==root_proc) then

    if(SED_cw=='T') then

        open(21,file='SED/SED_k_w.dat')

        allocate(omega(n_omega))
        allocate(sed(n_omega))

        write(21,*) 'kx    ky    kz    omega    SED'

        do i=1,n_k

            sed=0.0
            do j=1,n_f

                write(file_id, '(i0,A1,i0)') i,'_',j
                file_name = 'NMAw/NMAw_' // trim(adjustl(file_id)) // '.dat'
                open(1,file = trim(file_name))
                read(1,*)
                read(1,*)
                read(1,*)
                do i_step=1, n_omega
                    read(1,*) omega(i_step),sed_omega(i_step)
                enddo
                close(1)

                sed=sed+sed_omega

            enddo

            do i_step=1, n_omega
                write(21,'(5E20.10)') wavevector(:,i),omega(i_step),sed(i_step)
            enddo
 
        enddo

        close(21)
        deallocate(omega)
        deallocate(sed)

    endif

    if(DOS_cw=='T') then
 
        allocate(DOS(n_omega))
        allocate(omega(n_omega))
        DOS=0.0
        do i=1,n_k
            do j=1,n_f

                write(file_id, '(i0,A1,i0)') i,'_',j
                file_name = 'NMAw/NMAw_' // trim(adjustl(file_id)) // '.dat'
                open(1,file = trim(file_name))
                read(1,*)
                read(1,*)
                read(1,*)
                do i_step=1, n_omega
                    read(1,*) omega(i_step),sed_omega(i_step)
                enddo
                close(1)
                DOS=DOS+sed_omega

            enddo
        enddo

        open(22,file='DOS/DOS_w.dat')
        write(22,*) 'omega    DOS'
        do i_step=1, n_omega
        write(22,'(2E20.10)') omega(i_step),DOS(i_step)
        enddo
        close(22)
        deallocate(DOS)
        deallocate(omega)

    endif

!------------------------------------------------------------------------
write(*,*) "Temporal NMA calculation is successfully done!"
write(*,*) ' '
write(*,*) '------------------------------------------------------------------------'
write(*,*) ' '
write(*,*) "######## IV. The output files:"
write(*,'(A17)',advance='no') '1. NMAt_*_*.dat'
n=1
if(NMAw_cw=='T') then
n=n+1
write(*,'(I2,A14)',advance='no') n,'. NMAw_*_*.dat'
endif
if(SED_cw=='T') then
n=n+1
write(*,'(I2,A13)',advance='no') n,'. SED_k_w.dat'
endif
if(DOS_cw=='T') then
n=n+1
write(*,'(I2,A11)',advance='no') n,'. DOS_w.dat'
endif
write(*,*) '.'
endif

goto 300

!--------------------------------- calculation block-II ----------------------------

200 continue

open(1,file='CONTROL.WPPT')
read(1,*)
read(1,*) char0,Ln
read(1,*) char0,num
read(1,*) char0,num_cell
read(1,*) char0,n_k
close(1)

!----------------------------------files checking-------------------------------

folder_path = './periodicity.dat'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(folder_exists) THEN
    open(1,file='periodicity.dat')
    read(1,*) num1

    if(num1.ne.num) then
    if(myid==root_proc) then
    write(*,*)"ERROR: The number of atoms is inconsistent between CONTROL and periodicity.dat..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
    endif
    close(1)
ELSE
    if(myid==root_proc) then
    write(*,*)"ERROR: The file of periodicity.dat does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

open(1,file='periodicity.dat')
read(1,*)
num_cell1=1
do i=1,num
read(1,*) para,para,para,para
if(para>num_cell1) then
num_cell1=int(para)
endif
enddo
close(1)

if(num_cell1.ne.num_cell) then
    if(myid==root_proc) then
    write(*,*)"ERROR: The number of atoms in primitive cell atoms inconsistent..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
endif

folder_path = './Eigenvector.dat'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
 
IF(.NOT. folder_exists) THEN
    if(myid==root_proc) then
    write(*,*)"ERROR: The file of Eigenvector.dat does not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF

folder_path = './vx.bin'
INQUIRE(FILE=folder_path, EXIST=folder_exists)
IF(folder_exists) INQUIRE(FILE='./vy.bin', EXIST=folder_exists)
IF(folder_exists) INQUIRE(FILE='./vz.bin', EXIST=folder_exists)
 
IF(.NOT. folder_exists) THEN
    if(myid==root_proc) then
    write(*,*)"ERROR: The files of v*.bin do not exist..."
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    call MPI_FINALIZE(ierr)
    stop
END IF
 
if (myid==root_proc) then

    folder_path = './Spatial'
    INQUIRE(FILE=folder_path, EXIST=folder_exists)
     
    IF (folder_exists) THEN
        call system("rm -fr Spatial/*")
    ELSE
        call system("mkdir Spatial")
    END IF
    write(*,*) ''
    write(*,*) "######## I. Files checked!"
    write(*,*) " "
    write(*,*) '------------------------------------------------------------------------'

endif

call MPI_Barrier(MPI_COMM_WORLD,ierr)

!---------------------------------files reading-------------------------------

open(1,file='periodicity.dat')
read(1,*)
allocate(cell_position(num,5))           ! See the format in manual
do i=1,num
    read(1,*) cell_position(i,:)
end do
close(1)
allocate(sqrt_mass(num),coeff(num,3))
sqrt_mass=sqrt(cell_position(:,5))

n_f=num_cell*3
allocate(eigenvector(n_k,n_f,num_cell,3))
open(1,file='Eigenvector.dat')
do i=1,n_k
    do j=1,n_f
        do k=1,num_cell
            do x=1,3
                read(1,*) eigen(:)
                eigenvector(i,j,k,x)=cmplx(eigen(1),-eigen(2),kind=kind(0.0d0))
            enddo
        enddo
    enddo
enddo
close(1)
 
if (myid==root_proc) then
  
    write(*,*) ' '
    write(*,*) 'The atoms in MD inputs:',num,'; in primitive cell:',num_cell,'.'
    write(*,*) 'The nstep:',Ln,'.'
    write(*,'(A20,3I5,A3)') 'The supercell size:', &
    int(maxval(cell_position(:,1))), &
    int(maxval(cell_position(:,2))), &
    int(maxval(cell_position(:,3))), '.'
    write(*,*) 'Wavevector number:',n_k,'; branch number:',n_f,'.'
    write(*,*) ' '
    write(*,*) "######## II. Pre-prepared files have been successfully read"
    write(*,*) "########       and settings are configured!"
    write(*,*) ' '
    write(*,*) '------------------------------------------------------------------------'

endif

call MPI_Barrier(MPI_COMM_WORLD,ierr)

!----------------------------------------------------------------------------------------------

if (myid==root_proc) then
    write(*,*) ' '
    write(*,*) "######## III. The calculation is beginning..."
endif
 
!---------------------------------------------------------------------------------------------

npieces=int(Ln/int(huge(i)/num)*10+1)
if(npieces<10) then
    npieces=10  !default
endif
Ln2=Ln/npieces
if(mod(Ln,npieces)/=0) Ln2=Ln2+1
npieces=(Ln-1)/Ln2+1

allocate(ve_x(num,Ln2))
allocate(ve_y(num,Ln2))
allocate(ve_z(num,Ln2))
do x=1,3
    call open_velocity(velocity_files(x),handles(x))
enddo
  
do ipiece=1,npieces
    n_this=min(Ln2,Ln-(ipiece-1)*Ln2)
    if(myid==root_proc) then
        write(*,'(A31,2I7)') '          In calculating block',ipiece,npieces
    endif

    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    offset=int(num,MPI_OFFSET_KIND)*int(Ln2,MPI_OFFSET_KIND)*(ipiece-1)*8_MPI_OFFSET_KIND
    call read_velocity(handles(1),ve_x,offset)
    call read_velocity(handles(2),ve_y,offset)
    call read_velocity(handles(3),ve_z,offset)

    do i=1,recvcount
        m=(first_mode+i-2)/n_f+1
        n=mod(first_mode+i-2,n_f)+1
        
        write(file_id, '(i0,A1,i0)') m,'_',n
        file_name = 'Spatial/Spatial_' // trim(adjustl(file_id)) // '.dat'
        if(ipiece==1) then
            open(1,file = trim(file_name),status='replace',action='write')
            write(1,*) 'Spatial-time Modal velocity.'
            write(1,'(A11,I4,A10,I5,I8)') 'wavevector:',m,'Branch:',n,num
            write(1,*) ' id   real   imag'
        else
            open(1,file=trim(file_name),status='old',position='append',action='write')
        endif

        do j_num=1,num                 ! all atoms position
            k=int(cell_position(j_num,4))
            coeff(j_num,:)=eigenvector(m,n,k,:)*sqrt_mass(j_num)
        enddo

        do i_step=1,n_this                 ! time step
            do j_num=1,num
                temp1=coeff(j_num,1)*ve_x(j_num,i_step)+coeff(j_num,2)*ve_y(j_num,i_step)+coeff(j_num,3)*ve_z(j_num,i_step)
                write(1,'(I8,2E15.7)') j_num,real(temp1),aimag(temp1)
            enddo
            write(1,*)
        enddo
        close(1)
    enddo
enddo

do x=1,3
    call MPI_File_close(handles(x),ierr)
enddo
deallocate(ve_x,ve_y,ve_z,coeff,sqrt_mass)

call MPI_Barrier(MPI_COMM_WORLD,ierr)

!------------------------------------------------------------------------
if(myid==root_proc) then


write(*,*) "NMA_spatial calculation is successfully done!"
write(*,*) ' '
write(*,*) '------------------------------------------------------------------------'
write(*,*) ' '
write(*,*) "######## IV. The output files:"
write(*,'(A19)',advance='no') '1. Spatial_*_*.dat'
write(*,*) '.'

endif

300 continue

if(myid==root_proc) then

write(*,*) ' '
write(*,*) '------------------------------------------------------------------------'
write(*,*) ' '
write(*,*) "Thank you for your using!"

call CPU_TIME(time1)
write(*,*) 'The used times:',time1-time0,'seconds.'

endif

call MPI_FINALIZE(ierr)

contains

subroutine check(ok,message)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: message
    integer :: code
    logical :: failed,any_failed
    failed=.not.ok
    call MPI_Allreduce(failed,any_failed,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,code)
    if(.not.any_failed) return
    if(failed) write(*,*) 'ERROR on rank',myid,': ',message
    call MPI_BARRIER(MPI_COMM_WORLD,code)
    call MPI_FINALIZE(code)
    stop
end subroutine

subroutine open_velocity(name,handle)
    character(len=*), intent(in) :: name
    integer, intent(out) :: handle
    integer :: code

    call MPI_File_open(MPI_COMM_WORLD,name,MPI_MODE_RDONLY,MPI_INFO_NULL,handle,code)
    call check(code==MPI_SUCCESS, 'Cannot open '//name)
end subroutine

subroutine read_velocity(handle,values,position)
    integer, intent(in) :: handle
    double precision, contiguous, intent(out) :: values(:,:)
    integer(kind=MPI_OFFSET_KIND), intent(in) :: position
    integer :: code,got,read_status(MPI_STATUS_SIZE)

    call MPI_File_read_at_all(handle,position,values,num*n_this,MPI_DOUBLE_PRECISION,read_status,code)
    call check(code==MPI_SUCCESS, 'Cannot read velocity block')
    got=0
    call MPI_Get_count(read_status,MPI_DOUBLE_PRECISION,got,code)
    call check(code==MPI_SUCCESS.and.got==num*n_this, 'Incomplete velocity block')
end subroutine

end program
