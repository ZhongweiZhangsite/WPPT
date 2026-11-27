!GNU GENERAL PUBLIC LICENSE
!                      Version 3, 29 June 2007

!Copyright (C) 2007 Free Software Foundation, Inc. <https://fsf.org/>
!Everyone is permitted to copy and distribute verbatim copies
!of this license document, but changing it is not allowed.

!-----to calculate and write the phonon coherence from a parallel running code


module wl_trans_spatial

   contains  

attributes(global)subroutine Cal_spatial(modal_velocity,cell_position,cell_period,width_coh,&
     vector_target,do_id,Size_WP,ndimen,extent,wavelet_results_node)
     
implicit none

double complex,intent(in):: modal_velocity(:)
double precision,intent(in):: cell_position(:,:),cell_period(:,:)
double precision,intent(in):: width_coh(:),vector_target(:),extent(:)
integer,intent(in):: do_id(:)
double precision,value:: Size_WP
integer,value:: ndimen

integer:: displace0,displace,width_number
integer:: j,ia,Ln
double precision:: width,temp1,temp3,temp4,x1(3),x2(3)
double precision:: a1(3),a2(3)
double precision,parameter:: pi=acos(-1.0d0)
double complex:: tmp1,tmp2,tmp3
double precision,intent(out):: wavelet_results_node(:,:)

displace0=blockDim%x*(blockIdx%x-1)+threadIdx%x
if(displace0>size(wavelet_results_node,2)) return

displace=do_id(displace0)

width_number=size(width_coh)
width=maxval(width_coh)
  
x1(:)=cell_position(displace,:)

a1=max(x1-1.1d0*Size_WP*width,0.0d0)
a2=min(x1+1.1d0*Size_WP*width,extent)
 
Ln=size(cell_position,1)

if(all(a2(1:ndimen)-a1(1:ndimen)>2.0d0*Size_WP*width)) then

  do j=1,width_number

      width=width_coh(j)

      temp1=0.0d0;tmp3=(0.0d0,0.0d0)
      
      do ia=1,Ln

          x2(:)=cell_position(ia,:)
          temp4=sum((x2(1:ndimen)-x1(1:ndimen))**2)
                          
          if(temp4<(Size_WP*width)**2) then

               temp3=vector_target(1)*(cell_period(ia,1)-cell_period(displace,1))+&
                     vector_target(2)*(cell_period(ia,2)-cell_period(displace,2))+&
                     vector_target(3)*(cell_period(ia,3)-cell_period(displace,3))

               tmp1=exp(cmplx(0.0d0,2.0d0*pi*temp3,kind=kind(0.0d0)))*exp(-temp4/width**2*4.0d0*log(2.0d0))
               tmp2=tmp1*modal_velocity(ia)
                      
               temp1=temp1+real(tmp1)**2+aimag(tmp1)**2
               tmp3=tmp3+tmp2
                      
          endif
      
       enddo
      
      temp1=sqrt(temp1)
      
      wavelet_results_node(j,displace0)=real(tmp3/temp1)**2+aimag(tmp3/temp1)**2
      wavelet_results_node(j,displace0)=wavelet_results_node(j,displace0)/sqrt(width)
             
  enddo
  
else

     wavelet_results_node(:,displace0)=0.0d0

endif


end subroutine Cal_spatial

end module wl_trans_spatial
