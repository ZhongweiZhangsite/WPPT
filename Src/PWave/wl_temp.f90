 !GNU GENERAL PUBLIC LICENSE
!                      Version 3, 29 June 2007

!Copyright (C) 2007 Free Software Foundation, Inc. <https://fsf.org/>
!Everyone is permitted to copy and distribute verbatim copies
!of this license document, but changing it is not allowed.

!-----to calculate and write the phonon coherence from a parallel running code

module wl_trans_temp

   contains
   attributes(global)subroutine Cal_temp_1D(modal_velocity,width_coh,&
    omega_target,Size_WP,time,dt,Step_displace,wavelet_results_node)

implicit none
double complex,intent(in):: modal_velocity(:)
double precision,intent(in):: width_coh(:),time(:)
double precision,value:: omega_target,Size_WP,dt
integer,value:: Step_displace

integer:: displace,center,a1,a2,width_number
integer:: j,ia
double precision:: width,temp1,temp3,temp4
double precision,parameter:: pi=acos(-1.0d0)
double complex:: tmp1,tmp2,tmp3
double precision,intent(out):: wavelet_results_node(:,:)

displace=blockDim%x*(blockIdx%x-1)+threadIdx%x
if(displace>size(wavelet_results_node,2)) return

center=displace*Step_displace

width_number=size(width_coh)
width=maxval(width_coh)

a1=max(1,center-ceiling(1.1d0*Size_WP*width/dt))
a2=min(size(time),center+ceiling(1.1d0*Size_WP*width/dt))

if(dble(a2-a1)*dt>=2.0d0*Size_WP*width) then

    do j=1,width_number
         
        width=width_coh(j)
         
        a1=max(1,center-ceiling(1.1d0*Size_WP*width/dt))
        a2=min(size(time),center+ceiling(1.1d0*Size_WP*width/dt))

        temp1=0.0d0;tmp3=cmplx(0.0d0,0.0d0,kind=kind(0.0d0))
        
        do ia=a1,a2
              
            temp3=omega_target*(time(ia)-time(center))
            temp4=(time(ia)-time(center))**2
                            
            if(temp4<(Size_WP*width)**2) then
                
                tmp1=exp(cmplx(0.0d0,2.0d0*pi*temp3,kind=kind(0.0d0)))*exp(-temp4/width**2*4.0d0*log(2.0d0))
                tmp2=tmp1*modal_velocity(ia)
                    
                temp1=temp1+real(tmp1)**2+aimag(tmp1)**2
                tmp3=tmp3+tmp2
                        
            endif

        enddo
        
        temp1=sqrt(temp1)
        wavelet_results_node(j,displace)=real(tmp3/temp1)**2+aimag(tmp3/temp1)**2
        wavelet_results_node(j,displace)=wavelet_results_node(j,displace)/sqrt(width)
               
    enddo
         
else

    wavelet_results_node(:,displace)=0.0d0

endif

end subroutine Cal_temp_1D
end module wl_trans_temp
