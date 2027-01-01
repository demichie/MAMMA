! Compile with gfortran -fcheck=all src/geometry.f90 tests/geometry_c2.f90
program geometry_c2
  use geometry
  implicit none
  character(30),parameter :: models(*)=[character(30) :: 'fixed','linear','trans1','trans2','trans3', &
       'linear_eccen','trans1_eccen','trans4_eccen','external','external_c1','external_c2']
  integer :: i,j,k
  real(8) :: x,e,r,der,rplus,rminus,eps,tab(301,3)
  z0=0d0; zN=30d0; comp_cells=30
  radius_min=5d0; radius_max=7d0; radius_fixed=6d0
  radius_z=15.3d0; radius_z_sig=4.5d0
  eccen_base=.1d0; eccen_top=.8d0; eccen_fixed=.2d0
  eccen_z_base=5.1d0; eccen_z_top=23.7d0; eccen_axis_b=3d0
  eps=1d-5
  do i=1,size(models)
     radius_model=models(i)
     call init_grid
     do j=0,300
        x=j/10d0
        k=min(j/10+1,comp_cells)
        call update_radius(x)
        r=radius
        der=d_qradius
        call profile_value(eccen_stag,k,x-z_stag(k),e,rplus)
        if (abs(f_eccen_b-sqrt(2*sqrt(1-e**2)/(2-e**2)))>1d-12) error stop 'eccentricity'
        if (r<minval(radius_stag(k:k+1))-1d-12.or.r>maxval(radius_stag(k:k+1))+1d-12) error stop 'overshoot'
        if (mod(j,10)==0.and.abs(r-radius_stag(j/10+1))>1d-12) error stop 'changed sample'
        if (radius_model=='linear'.and.abs(r-5-x/15)>1d-12) error stop 'linear'
        if (radius_model=='trans4_eccen'.and.abs(r*(1-e**2)**.25d0-3)>1d-12) error stop 'axis'
        if (i==size(models)-2) tab(j+1,:)=[r,der,e]
        if (i>size(models)-2) then
           if (maxval(abs(tab(j+1,:)-[r,der,e]))>1d-12) error stop 'external aliases'
        endif
        if (j==0.or.j==300) cycle
        call update_radius(x-eps)
        rminus=radius
        call update_radius(x+eps)
        rplus=radius
        if (abs((rplus**2-rminus**2)/(2*eps)-der)>1d-7) error stop 'area derivative'
        if (mod(j,10)==0) then
           call update_radius(x-eps)
           rminus=d_qradius
           call update_radius(x+eps)
           rplus=d_qradius
           if (abs(rplus+rminus-2*der)>1d-7) error stop 'curvature jump'
        endif
     enddo
     deallocate(z_stag,z_comp,radius_stag,eccen_stag)
     print *,trim(radius_model),' OK'
  enddo
end program
