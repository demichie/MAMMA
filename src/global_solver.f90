! Global two-point boundary value solver for the isothermal model.
module global_solver
  use ieee_arithmetic, only: ieee_is_finite
  use parameters, only: nv=>n_vars,n_eqns,n_cry,n_gas,method_of_moments_flag,shooting, &
       step_tol,dz_limit,idx_alfa_first,idx_alfa_last,idx_cry_first
  use geometry, only: z0,zn,zeta_exit,comp_cells,update_radius,radius
  use constitutive, only: frag_thr,frag_eff,fragmentation_model,explosive_flag, &
       zeta_lith,sound_speeds,drag_funct,rho_mix,rho_1,rho_2,tau_p,drag_funct_model,p_relax_model, &
       beta_cap_width,crystallization_model,beta_max,beta0,tau_c,f_beta_eq,beta_eq,p_1,solub,solub_exp,exsol_model
  use equations, only: eval_fluxes_qp,eval_nonhyperbolic_terms_qp,phys_var_qp, &
       isothermal,lateral_degassing_flag,total_lithics_flux
  use init, only: init_steady,u1_in,p_out
  use steady_solver, only: eval_jacobian,zeta,integrate_equations,fluxes_old,nh_terms_old
  use inpout, only: output_steady
  implicit none
  private
  public :: global_run
  integer,parameter :: dp=kind(1.d0)
  type column
     integer :: n=0,j=0,k=0
     logical :: sonic=.false.,matched=.false.
     real(dp) :: pc=0,width=0,target=0,du_rel=0
     real(dp),allocatable :: z(:),q(:,:),gap(:,:),jump(:),base(:)
  end type
  type(column) :: trial
contains
  subroutine collect(x,v,fragmented)
    real(dp),intent(in)::x,v(:)
    logical,intent(in)::fragmented
    if(fragmented.and.trial%j==0)trial%j=trial%n
    trial%n=trial%n+1
    trial%z(trial%n)=x
    trial%q(:,trial%n)=v
  end subroutine

  ! Only construct a starting profile here. Newton determines both inlet
  ! velocities, the active outlet constraint and the event locations.
  subroutine predict(c,ok)
    type(column),intent(out)::c
    logical,intent(out)::ok
    real(dp)::v(nv),u,lo,hi,x,xp,xm,p1,p2,ma,tol,lim,distance,best
    integer::flag,i,budget
    tol=step_tol
    lim=dz_limit
    step_tol=max(tol,5.d-4)
    dz_limit=0
    zeta_exit=zn
    budget=20*comp_cells+4
    allocate(trial%z(budget),trial%q(nv,budget),fluxes_old(nv),nh_terms_old(nv))
    lo=0
    hi=huge(hi)
    u=merge(u1_in,1.d0,u1_in>0)
    best=huge(best)
    ok=.false.
    do i=1,55
       call update_radius(z0)
       call init_steady(u,v)
       call phys_var_qp(v)
       trial%n=0
       trial%j=0
       call collect(z0,v,.false.)
       ma=0
       p1=0
       call integrate_equations(v,.false.,x,xp,xm,flag,p1,p2,ma,collect)
       if(flag<=0.and.zeta==zn.and.ma<1.and.p1>=p_out)then
          lo=u
          distance=min(1-ma,p1/p_out-1)
          if(distance<best)then
             best=distance
             c%n=trial%n
             c%j=trial%j
             c%z=trial%z(:c%n)
             c%q=trial%q(:,:c%n)
             c%base=c%q(:,1)
             c%sonic=1-ma<p1/p_out-1
             ok=.true.
          end if
          if(distance<merge(.25d0,.03d0,c%sonic))exit
       else
          hi=u
       end if
       if(hi==huge(hi))then
          u=2*u
       else
          u=.5d0*(lo+hi)
       end if
       if(hi-lo<max(lo,1.d-10)*1.d-8)exit
    end do
    step_tol=tol
    dz_limit=lim
    deallocate(trial%z,trial%q,fluxes_old,nh_terms_old)
    if(ok)write(*,*)'Global predictor: trials, nodes, front, velocity, outlet distance',i,c%n,c%j,c%q(3,1),best
  end subroutine

  subroutine node(x,v,gas,f,s,m,a,b,delta)
    real(dp),intent(in)::x,v(:)
    logical,intent(in)::gas
    real(dp),intent(out)::f(:),s(:),m
    real(dp),optional,intent(out)::a(:,:),b(:,:)
    real(dp),optional,intent(in)::delta(2)
    real(dp)::one(nv),cs
    zeta=x
    zeta_lith=x
    frag_eff=merge(1.d0,0.d0,gas)
    call update_radius(x)
    call eval_fluxes_qp(r_qp=v,r_flux=f)
    call eval_nonhyperbolic_terms_qp(r_qp=v,r_nh_term_impl=s)
    if(present(delta))then
       s(2)=-radius**2*delta(1)/real(tau_p,dp)
       s(4)=s(4)+radius**2*real(drag_funct*rho_mix/(rho_1*rho_2),dp)*(delta(2)-(v(4)-v(3)))
    end if
    f(5)=v(5)
    s(5)=0
    call phys_var_qp(v)
    call sound_speeds(cs,m)
    if(present(a))then
       one=1
       call eval_jacobian(v,one,0.d0,one,a)
       call eval_jacobian(v,one,1.d0,one,b)
       b=a-b
    end if
  end subroutine

  subroutine cells(c,q,z,gap,r,f,m,a,b)
    type(column),intent(in)::c
    real(dp),intent(in)::q(:,:),z(:),gap(:,:)
    real(dp),intent(out)::r(:,:),f(:,:),m(:)
    real(dp),optional,intent(out)::a(:,:,:),b(:,:,:)
    real(dp)::s(nv,c%n),h,back,fw,ratio,df(nv),target
    integer::i
    do i=1,c%n
       if(present(a))then
          call node(z(i),q(:,i),c%j>0.and.i>c%j,f(:,i),s(:,i),m(i),a(:,:,i),b(:,:,i),gap(:,i))
       else
          call node(z(i),q(:,i),c%j>0.and.i>c%j,f(:,i),s(:,i),m(i),delta=gap(:,i))
       end if
    end do
    do i=1,c%n-1
       h=z(i+1)-z(i)
       df=f(:,i+1)-f(:,i)
       r(:,i)=df-h*s(:,i+1)
       r(2,i)=df(2)-h*s(2,i)
       if(i>1)then
          ratio=h/(z(i)-z(i-1))
          back=back_weight(i,c%j,ratio)
          target=r(2,i)
          r(:,i)=r(:,i)+back*df-back*ratio*(f(:,i)-f(:,i-1))
          r(2,i)=target
       end if
       if(i<c%n-1)then
          ratio=h/(z(i+2)-z(i+1))
          fw=forward_weight(i,c%j,ratio)
          r(2,i)=r(2,i)+fw*df(2)-fw*ratio*(f(2,i+2)-f(2,i+1))
       end if
       if(c%matched.and.i==c%j)then
          r(:,i)=r(:,i)+c%width*s(:,i+1)-c%jump
          r(2,i)=gap(1,i)-c%target
       end if
    end do
  end subroutine

  real(dp) function back_weight(i,j,r)
    integer::i,j
    real(dp)::r
    back_weight=0
    if(r>2.4d0.or.(j>0.and.i>=j.and.i<=j+4))return
    back_weight=r/(1+r)
  end function
  real(dp) function forward_weight(i,j,r)
    integer::i,j
    real(dp)::r
    forward_weight=0
    if(r>2.4d0.or.i==j-1)return
    forward_weight=r/(1+r)
  end function

  subroutine boundary(c,q,z,gap,m,unit,bc,event,w)
    type(column),intent(in)::c
    real(dp)::q(:,:),z(:),m(:),gap(:,:),unit(:,:),bc(:),event(2),w(2),h,k
    integer::n
    n=c%n
    h=z(n)-z(n-1)
    k=z(n-1)-z(n-2)
    w(2)=-h*h/(k*(2*h+k))
    w(1)=1-w(2)
    bc(1:2)=(q(1:2,1)-c%base(1:2))/unit(1:2,1)
    bc(3:nv-2)=(q(5:,1)-c%base(5:))/unit(5:,1)
    bc(nv-1)=merge(m(n)-1,q(1,n)/p_out-1,c%sonic)
    bc(nv)=(dot_product(w,gap(1,n-1:n-2:-1))-gap(1,n))/unit(1,n)
    event=0
    if(c%j>0)event(1)=sum(q(idx_alfa_first:idx_alfa_last,c%j))-frag_thr
    if(c%k>0)event(2)=q(1,c%k)/c%pc-1
  end subroutine

  ! Assemble the four block diagonals of the variable-step BDF2 stencil.
  ! Row 2 uses the opposite direction to propagate the pressure mode.
  subroutine stencil(c,i,z,a,b,d)
    type(column)::c
    integer::i
    real(dp)::z(:),a(:,:,:),b(:,:,:),d(nv,nv,-1:2),h,r,t
    h=z(i+1)-z(i)
    d=0
    d(:,:,0)=-a(:,:,i)
    d(:,:,1)=a(:,:,i+1)-h*b(:,:,i+1)
    if(i>1)then
       r=h/(z(i)-z(i-1))
       t=back_weight(i,c%j,r)
       d(:,:,-1)=t*r*a(:,:,i-1)
       d(:,:,0)=d(:,:,0)-t*(1+r)*a(:,:,i)
       d(:,:,1)=d(:,:,1)+t*a(:,:,i+1)
    end if
    d(2,:,-1)=0
    d(2,:,0)=-a(2,:,i)-h*b(2,:,i)
    d(2,:,1)=a(2,:,i+1)
    if(i<c%n-1)then
       r=h/(z(i+2)-z(i+1))
       t=forward_weight(i,c%j,r)
       d(2,:,0)=d(2,:,0)-t*a(2,:,i)
       d(2,:,1)=d(2,:,1)+t*(1+r)*a(2,:,i+1)
       d(2,:,2)=-t*r*a(2,:,i+2)
    end if
    if(c%matched.and.i==c%j)then
       d(:,:,1)=d(:,:,1)+c%width*b(:,:,i+1)
       d(2,:,:)=0
       d(2,1:2,0)=[-1.d0,1.d0]
    end if
  end subroutine
  subroutine newton(c,ok,polish_only)
    type(column),intent(inout)::c
    logical,intent(out)::ok
    logical,intent(in),optional::polish_only
    integer::n,k,ld,nn,i,j,l,ii,jj,u,r0,col,it,info,nrhs,ev(2),k0,k1,t,polishes
    integer,allocatable::piv(:)
    real(dp),allocatable::unit(:,:),scale(:,:),low(:,:),a(:,:,:),b(:,:,:),f(:,:),m(:),r(:,:), &
         ab(:,:),rhs(:,:),shape_z(:,:),work(:,:),rp(:,:),rm(:,:),dz(:),dq(:,:),y(:,:),x(:),g(:,:),mm(:)
    real(dp)::d(nv,nv,-1:2),bc(nv),event(2),w(2),ends(2,nv),v(nv),h,ma,mb,cs, &
         small(2,3),de(2),det,rad,alpha,norm,trust,step,mass,defect,zz,eps,err
    logical::precise,henry
    integer::onset
    ok=.false.
    n=c%n
    if(n<4.or.c%j==1.or.c%j>=n)return
    nn=n*nv
    k=3*nv-1
    ld=3*k+1
    ev=[c%j,c%k]
    nrhs=1+count(ev>0)
    allocate(unit(nv,n),scale(nv,n-1),low(nv,n),a(nv,nv,n),b(nv,nv,n),f(nv,n),m(n),r(nv,n-1), &
         ab(ld,nn),rhs(nn,nrhs),shape_z(n,2),work(nv,n),rp(nv,n-1),rm(nv,n-1),dz(n),dq(nv,n), &
         y(nv,n),x(n),g(2,n),mm(n),piv(nn),stat=info)
    if(info/=0)return
    if(allocated(c%gap))deallocate(c%gap)
    allocate(c%gap(2,n))
    c%gap=c%q(2:4:2,:)-c%q(1:3:2,:)
    unit=max(abs(c%q),1.d-6)
    unit(1:2,:)=max(unit(1:2,:),1.d5)
    unit(3:4,:)=max(unit(3:4,:),.01d0)
    unit(5,:)=max(unit(5,:),1.d0)
    if(n_gas==2)unit(7,:)=max(abs(c%q(7,:)),1.d-8)
    shape_z=0
    do j=1,2
       if(ev(j)==0)cycle
       zz=c%z(ev(j))
       rad=min(.05d0*(zn-z0),zz-z0,zn-zz)
       if(j==2)rad=.5d0*min(zz-z0,zn-zz)
       if(nrhs==3)rad=min(rad,.45d0*abs(c%z(c%j)-c%z(c%k)))
       if(rad<=0)return
       shape_z(:,j)=max(0.d0,1-abs(c%z-zz)/rad)
    end do
    henry=n_gas==1.and.exsol_model=='Henry'.and..not.present(polish_only)
    onset=1
    if(henry)then
       if(c%base(6)<solub(1)*c%base(2)**solub_exp(1)*(1-1.d-9))then
          do i=1,n
             if(c%q(6,i)<solub(1)*c%q(2,i)**solub_exp(1)*(1-1.d-9))onset=i
          end do
       end if
       do i=onset+1,n
          c%q(6,i)=max(c%q(6,i),solub(1)*c%q(2,i)**solub_exp(1)*(1+1.d-13))
       end do
    end if
    low=0
    precise=.false.
    if(present(polish_only))precise=polish_only
    polishes=0
    step=0
    defect=0
    do it=1,65
       call cells(c,c%q,c%z,c%gap,r,f,m,a,b)
       call boundary(c,c%q,c%z,c%gap,m,unit,bc,event,w)
       mass=maxval(abs(f(1,:)/f(1,1)-1))
       ab=0
       rhs=0
       do i=1,n-1
          r0=i*nv-2
          call stencil(c,i,c%z,a,b,d)
          if(it==1)then
             do j=1,nv
                scale(j,i)=max(maxval(abs(d(j,:,0)*unit(:,i))),maxval(abs(d(j,:,1)*unit(:,i+1))))
             end do
             if(minval(scale(:,i))<=0)return
          end if
          k0=max(-1,1-i)
          k1=min(2,n-i)
          do t=k0,k1
             ii=i+t
             if(precise)then
                r(:,i)=r(:,i)+matmul(d(:,:,t),low(:,ii))
                d(:,1,t)=d(:,1,t)+d(:,2,t)
                d(:,3,t)=d(:,3,t)+d(:,4,t)
             end if
             do l=1,nv
                col=(ii-1)*nv+l
                u=2*k+1+r0-col
                ab(u+1:u+nv,col)=d(:,l,t)*unit(l,ii)/scale(:,i)
             end do
          end do
          rhs(r0+1:r0+nv,1)=-r(:,i)/scale(:,i)
       end do
       rhs(:nv-2,1)=-bc(:nv-2)
       rhs(nn-1:,1)=-bc(nv-1:)
       norm=max(maxval(abs(rhs(:,1))),maxval(abs(event)))
       if(.not.ieee_is_finite(norm))return
       if(precise)then
          defect=maxval(maxval(abs(r),dim=2)/max(1.d0,maxval(abs(f),dim=2)))
          if(polishes>0.and.defect<1.d-9.and.norm<1.d-10.and.mass<1.d-9)then
             ok=all(ieee_is_finite(c%q)).and.minval(c%q(:5,:))>0.and.minval(c%q(6:,:))>=-1.d-13
             write(*,*)'Global Newton: nodes, iterations, residual, mass error',n,it,defect,mass
             return
          end if
          if(polishes>=16)exit
       end if
       do i=1,nv-2
          col=merge(i,i+2,i<=2)
          ab(2*k+1+i-col,col)=1
       end do
       if(precise)ab(2*k+2,1)=unit(1,1)/unit(2,1)
       ends=0
       ends(2,1:2)=[1.d0,-1.d0]/unit(1,n)
       if(c%sonic)then
          call update_radius(zn)
          frag_eff=merge(1.d0,0.d0,c%j>0)
          do l=1,nv
             h=1.d-6*unit(l,n)
             v=c%q(:,n)
             v(l)=v(l)+h
             call phys_var_qp(v)
             call sound_speeds(cs,ma)
             v(l)=c%q(l,n)-h
             call phys_var_qp(v)
             call sound_speeds(cs,mb)
             ends(1,l)=(ma-mb)/(2*h)
          end do
       else
          ends(1,1)=1/p_out
       end if
       if(precise)then
          ends(:,1)=ends(:,1)+ends(:,2)
          ends(:,3)=ends(:,3)+ends(:,4)
       end if
       do l=1,nv
          col=nn-nv+l
          u=2*k+1+nn-col
          ab(u-1:u,col)=ends(:,l)*unit(l,n)
          do i=1,2
             ab(u+i*nv,col-i*nv)=-w(i)*ends(2,l)*unit(l,n-i)
          end do
       end do
       ! Differentiate only the mobile mesh columns by centred differences.
       jj=1
       do j=1,2
          if(ev(j)==0)cycle
          jj=jj+1
          eps=1.d-3
          call cells(c,c%q,c%z+eps*shape_z(:,j),c%gap,rp,work,mm)
          call cells(c,c%q,c%z-eps*shape_z(:,j),c%gap,rm,work,mm)
          rhs(nv-1:nn-2,jj)=reshape((rm-rp)/(2*eps*scale),[nv*(n-1)])
       end do
       call dgbsv(nn,k,k,nrhs,ab,ld,piv,rhs,nn,info)
       if(info/=0.or..not.all(ieee_is_finite(rhs)))return
       ! Schur complement for up to two independently moving events.
       small=0
       do j=1,nrhs
          do i=1,n
             r0=(i-1)*nv
             rhs(r0+1:r0+nv,j)=rhs(r0+1:r0+nv,j)*unit(:,i)
          end do
          if(c%j>0)then
             r0=(c%j-1)*nv
             small(1,j)=sum(rhs(r0+idx_alfa_first:r0+idx_alfa_last,j))
          end if
          if(c%k>0)small(2,j)=rhs((c%k-1)*nv+1,j)/c%pc
       end do
       small(:,1)=-event-small(:,1)
       de=0
       if(nrhs==3)then
          det=small(1,2)*small(2,3)-small(1,3)*small(2,2)
          if(abs(det)<tiny(det))return
          de(1)=(small(1,1)*small(2,3)-small(2,1)*small(1,3))/det
          de(2)=(small(2,1)*small(1,2)-small(1,1)*small(2,2))/det
       else if(nrhs==2)then
          j=merge(1,2,c%j>0)
          if(abs(small(j,2))<tiny(det))return
          de(j)=small(j,1)/small(j,2)
       end if
       dz=matmul(shape_z,de)
       jj=1
       do j=1,2
          if(ev(j)==0)cycle
          jj=jj+1
          rhs(:,1)=rhs(:,1)+de(j)*rhs(:,jj)
       end do
       dq=reshape(rhs(:,1),[nv,n])
       if(precise)then
          ! Retain tiny phase differences and sub-ULP species increments.
          c%du_rel=abs(dq(3,1)/c%q(3,1))
          c%gap=c%gap+dq(2:4:2,:)
          dq(1,:)=dq(1,:)+low(1,:)
          dq(6:,:)=dq(6:,:)+low(6:,:)
          y=c%q+dq
          do j=1,nv
             if(j>=2.and.j<=5)cycle
             where(abs(dq(j,:))<=256*spacing(c%q(j,:)))y(j,:)=c%q(j,:)
             low(j,:)=dq(j,:)-(y(j,:)-c%q(j,:))
          end do
          low(2,:)=low(1,:)
          y(2:4:2,:)=y(1:3:2,:)+c%gap
          c%q=y
          c%z=c%z+dz
          polishes=polishes+1
          cycle
       end if
       step=maxval(abs(dq/unit))
       if(norm<1.d-8.and.step<1.d-7.and.maxval(abs(de))<1.d-5.and.mass<1.d-9)then
          precise=.true.
          cycle
       end if
       trust=maxval(abs(dq/max(unit,1.d-4)))
       alpha=min(1.d0,.20d0/max(trust,1.d-20))
       do l=1,18
          y=c%q+alpha*dq
          x=c%z+alpha*dz
          if(minval(c%q(idx_cry_first,:))<1.d-10)y(idx_cry_first,:)=max(0.d0,y(idx_cry_first,:))
          if(all(x(2:)>x(:n-1)).and.minval(y(:5,:))>0.and.minval(y(6:,:))>=-1.d-13.and. &
               maxval(sum(y(idx_alfa_first:idx_alfa_last,:),dim=1))<1)then
             if(henry)then
                do i=onset+1,n
                   y(6,i)=max(y(6,i),solub(1)*y(2,i)**solub_exp(1)*(1+1.d-13))
                end do
             end if
             g=y(2:4:2,:)-y(1:3:2,:)
             call cells(c,y,x,g,rp,work,mm)
             call boundary(c,y,x,g,mm,unit,bc,event,w)
             err=max(maxval(abs(rp/scale)),maxval(abs(bc)),maxval(abs(event)))
             if(err<max(norm*(1-1.d-4*alpha),min(1.d0,10*trust**2)))exit
          end if
          alpha=alpha*.5d0
       end do
       if(l>18)exit
       c%q=y
       c%z=x
       c%gap=g
    end do
    write(*,*)'Global Newton rejected',n,it,norm,mass,polishes,step,defect
    flush(6)
  end subroutine
  subroutine remap(c,x)
    type(column)::c
    real(dp)::x(:)
    real(dp),allocatable::v(:,:)
    real(dp)::t,sat,slope,xsat,xd,eq
    integer::i,l,j,k,last
    allocate(v(nv,size(x)))
    last=0
    xsat=z0
    slope=0
    if(n_gas==1.and.exsol_model=='Henry'.and.c%j/=0.and..not.allocated(c%gap))then
       do i=1,c%n
          sat=solub(1)*c%q(2,i)**solub_exp(1)
          if(c%q(6,i)<sat*(1-1.d-9))last=i
       end do
       if(last>=2.and.last<c%n)then
          i=last
          slope=(c%q(6,i)-c%q(6,i-1))/(c%z(i)-c%z(i-1))
          sat=solub(1)*c%q(2,i)**solub_exp(1)
          eq=solub(1)*c%q(2,i+1)**solub_exp(1)
          xsat=c%z(i)+(sat-c%q(6,i))/(slope+(sat-eq)/(c%z(i+1)-c%z(i)))
       end if
    end if
    j=0
    k=0
    l=1
    do i=1,size(x)
       do while(l<c%n-1)
          if(x(i)<=c%z(l+1))exit
          l=l+1
       end do
       t=(x(i)-c%z(l))/(c%z(l+1)-c%z(l))
       v(:,i)=(1-t)*c%q(:,l)+t*c%q(:,l+1)
       ! Interpolation must stay on the correct side of Henry's law.
       if(last>=2.and.last<c%n.and.i>1)then
          eq=solub(1)*v(2,i)**solub_exp(1)
          if(l==last.and.t>0.and.t<1)then
             xd=c%q(6,l)+slope*(x(i)-c%z(l))
             v(6,i)=min(xd,eq*(1+1.d-13))
             if(xd<eq)v(7,i)=c%q(7,l)
          end if
          if(x(i)>xsat)v(6,i)=max(v(6,i),eq*(1+1.d-13))
       end if
       if(c%j>0)then
          if(x(i)==c%z(c%j))j=i
       end if
       if(c%k>0)then
          if(x(i)==c%z(c%k))k=i
       end if
    end do
    c%j=j
    c%k=k
    c%n=size(x)
    c%z=x
    call move_alloc(v,c%q)
  end subroutine

  subroutine mesh(c,level)
    type(column)::c
    integer::level
    integer::i,l,n,pieces(c%n-1),k
    real(dp)::lo,hi,t,extent,target
    real(dp)::h,grad,limit
    real(dp),allocatable::x(:)
    limit=(zn-z0)/comp_cells
    if(dz_limit>0)limit=min(limit,dz_limit)
    if(c%j==0.and..not.c%sonic)then
       ! Equal increments of distance plus log(distance) to resolve the vent.
       extent=(zn-z0)/min(10.d0,limit)+100*log(1+(zn-z0)/.01d0)
       n=level*ceiling(extent)+1
       allocate(x(n+20))
       x(1)=z0
       do i=2,n
          target=extent*(n-i)/(n-1)
          lo=0
          hi=zn-z0
          do k=1,60
             t=(lo+hi)/2
             if(t/min(10.d0,limit)+100*log(1+t/.01d0)<target)then
                lo=t
             else
                hi=t
             end if
          end do
          x(i+20)=zn-lo
       end do
       do i=2,21
          x(i)=z0+(x(22)-z0)*1.d-6*(5.d5)**((i-2)/19.d0)
       end do
       call remap(c,x)
       return
    end if
    do i=1,c%n-1
       h=c%z(i+1)-c%z(i)
       grad=maxval(abs(log(c%q(:4,i+1)/c%q(:4,i))))
       pieces(i)=level*max(1,ceiling(max(2*h/limit-1.d-9,grad/sqrt(step_tol))))
    end do
    allocate(x(sum(pieces)+21))
    x(1)=z0
    n=21
    do i=1,c%n-1
       do l=1,pieces(i)
          n=n+1
          x(n)=c%z(i)+(c%z(i+1)-c%z(i))*l/pieces(i)
       end do
       x(n)=c%z(i+1)
    end do
    do i=2,21
       x(i)=z0+(x(22)-z0)*1.d-6*(5.d5)**((i-2)/19.d0)
    end do
    call remap(c,x)
  end subroutine

  ! Project the full flux balance on d(p2-p1)/dz = 0.  Three solves
  ! with the same flux Jacobian give the slow field and the fast rates.
  subroutine reduced(v,x,side,eps,g,diff,rate,lambda,f,ok)
    real(dp)::v(:),x,eps,g(:),diff,rate,lambda,f(:)
    logical::side,ok
    real(dp)::a(nv,nv),b(nv,nv),s(nv),fp(nv),fm(nv),tmp(nv),m,unit(nv),row(nv),rhs(nv,3)
    integer::i,info,piv(nv)
    ok=.false.
    call node(x,v,side,f,s,m,a,b,[0.d0,v(4)-v(3)])
    call node(x+eps,v,side,fp,tmp,m)
    call node(x-eps,v,side,fm,tmp,m)
    unit=max(abs(v),.1d0)
    unit(:2)=max(unit(:2),1.d5)
    unit(6:5+n_gas)=max(abs(v(6:5+n_gas)),.01d0)
    do i=1,nv
       a(:,i)=a(:,i)*unit(i)
    end do
    row=maxval(abs(a),dim=2)
    if(any(row<=0))return
    rhs=0
    rhs(:,1)=s-(fp-fm)/(2*eps)
    rhs(2,2)=b(2,2)
    rhs(4,3)=1
    do i=1,nv
       a(i,:)=a(i,:)/row(i)
       rhs(i,:)=rhs(i,:)/row(i)
    end do
    call dgesv(nv,3,a,nv,piv,rhs,nv,info)
    if(info/=0)return
    do i=1,3
       rhs(:,i)=rhs(:,i)*unit
    end do
    rate=rhs(2,2)-rhs(1,2)
    if(.not.(rate>0.and.ieee_is_finite(rate)))return
    diff=(rhs(1,1)-rhs(2,1))/rate
    lambda=dot_product(b(4,:),rhs(:,3)-rhs(:,2)*((rhs(2,3)-rhs(1,3))/rate))
    g=rhs(:,1)+rhs(:,2)*diff
    ok=all(ieee_is_finite(g)).and.ieee_is_finite(lambda)
  end subroutine

  subroutine match(c,lp,lv,ok)
    type(column)::c
    real(dp)::lp,lv
    logical::ok
    real(dp)::v(nv),k1(nv),k2(nv),k3(nv),k4(nv),f0(nv),f(nv),jump(nv),eps,x,y,ds,rate,lam,dd, &
         target,width,change
    integer::j,i,it
    logical::valid
    j=c%j
    ok=.false.
    lp=0
    lv=0
    do it=1,5
       x=c%z(j)
       v=c%q(:,j)
       eps=min(.01d0,.25d0*(x-z0),.25d0*(zn-x))
       call reduced(v,x,.false.,eps,k1,dd,rate,lam,f0,valid)
       if(.not.valid)return
       lp=1/rate
       call reduced(v,x,.true.,eps,k1,target,rate,lam,f,valid)
       if(.not.valid.or.lam>=0)return
       lv=-1/lam
       width=6*lv
       if(lv<100*lp.or.6*lp>=x-c%z(j-1).or.width>=c%z(j+1)-x)return
       eps=min(eps,.25d0*(zn-x-width))
       ds=width/192
       do i=0,192
          y=x+i*ds
          call reduced(v,y,.true.,eps,k1,dd,rate,lam,f,valid)
          if(.not.valid)return
          if(i==192)exit
          call reduced(v+.5d0*ds*k1,y+.5d0*ds,.true.,eps,k2,dd,rate,lam,f,valid)
          if(.not.valid)return
          call reduced(v+.5d0*ds*k2,y+.5d0*ds,.true.,eps,k3,dd,rate,lam,f,valid)
          if(.not.valid)return
          call reduced(v+ds*k3,y+ds,.true.,eps,k4,dd,rate,lam,f,valid)
          if(.not.valid)return
          v=v+ds*(k1+2*k2+2*k3+k4)/6
          if(minval(v(:5))<=0.or.minval(v(6:))< -1.d-13.or.sum(v(idx_alfa_first:idx_alfa_last))>=1)return
       end do
       jump=f-f0
       if(.not.all(ieee_is_finite(jump)).or.abs(jump(1)/f0(1))>1.d-9)return
       jump(1)=0
       if(c%matched)then
          change=max(abs(target-c%target)/max(abs(target),1.d-14), &
               maxval(abs(jump-c%jump)/max(abs(f0),1.d0)))
          if(change<1.d-6)then
             ok=.true.
             return
          end if
       end if
       c%matched=.true.
       c%jump=jump
       c%target=target
       c%width=width
       call newton(c,valid,.true.)
       if(.not.valid)return
    end do
  end subroutine

  subroutine resolve(c,lp,lv,ok)
    type(column)::c
    logical::ok
    real(dp)::lp,lv,x,rad,h,edge,t,p1,p2,dist
    integer::j,left,right,sign,i,n,m,k
    real(dp),allocatable::grid(:),w(:,:)
    logical::tiny_layer
    integer::count_side(-1:1)
    ok=.false.
    j=c%j
    x=c%z(j)
    tiny_layer=lp<=0.or.lv<=0.or.lv>=100*lp
    rad=min(10*lp,.3d0*min(x-z0,zn-x))
    if(c%k>0)rad=min(rad,.45d0*abs(c%z(c%k)-x))
    if(tiny_layer)rad=0
    left=j-1
    right=j+1
    do while(x-c%z(left)<rad)
       left=left-1
    end do
    do while(c%z(right)-x<rad)
       right=right+1
    end do
    allocate(w(1792,-1:1))
    do sign=-1,1,2
       edge=abs(c%z(merge(left,right,sign<0))-x)
       if(tiny_layer)then
          h=min(128*spacing(x),edge/56)
          n=1791
          do i=1,n
             k=i/32
             t=mod(i,32)/32.d0
             p1=0
             if(k>0)p1=h*(edge/h)**((k-1)/55.d0)
             p2=h*(edge/h)**(k/55.d0)
             w(i,sign)=x+sign*((1-t)*p1+t*p2)
          end do
       else
          h=max(4*spacing(max(abs(x),zn-z0)),min(lp,lv)/10)
          n=max(0,ceiling(16*log(edge/h)))
          if(n>size(w,1))return
          do i=1,n
             dist=h*(edge/h)**((i-1.d0)/n)
             w(i,sign)=x+sign*dist
          end do
       end if
       count_side(sign)=n
    end do
    n=count_side(-1)
    m=count_side(1)
    grid=[c%z(:left),w(n:1:-1,-1),x,w(:m,1),c%z(right:)]
    if(any(grid(2:)<=grid(:size(grid)-1)))return
    call remap(c,grid)
    call newton(c,ok)
  end subroutine
  subroutine crystals(c,ok)
    type(column)::c
    logical::ok
    real(dp)::pc,slope,h,x,grad,short,long,length,step,span,t,dist,reach,edge,dr,spacing0,spacing1, &
         pos(0:20000),density(0:20000),beta,lo,hi
    integer::i,j,l,side,join(-1:1),count_side(-1:1),n,m
    real(dp),allocatable::grid(:),w(:,:)
    if(crystallization_model/='Vitturi2010'.or.beta_max(1)<=beta0(1))return
    ! Locate the unregularised crossing and the corresponding pressure window.
    beta=beta_cap_width
    beta_cap_width=0
    lo=c%q(1,c%n)
    hi=c%q(1,1)
    do i=1,60
       pc=.5d0*(lo+hi)
       p_1=cmplx(pc,0.d0,dp)
       call f_beta_eq
       if(real(beta_eq(1),dp)>=beta_max(1))then
          lo=pc
       else
          hi=pc
       end if
    end do
    pc=lo
    p_1=cmplx(pc*(1+1.d-8),1.d-20,dp)
    call f_beta_eq
    slope=abs(aimag(beta_eq(1)))/1.d-20
    beta_cap_width=beta
    if(pc<=c%q(1,c%n).or.pc>=c%q(1,1)*(1-1.d-12).or.slope<=0)return
    ok=.false.
    short=huge(short)
    long=0
    j=0
    do i=1,c%n-1
       if(c%q(1,i)>=pc.and.c%q(1,i+1)<pc)j=i
       if(c%q(1,i)<pc-beta/slope.or.c%q(1,i+1)>pc+beta/slope)cycle
       grad=(c%q(1,i)-c%q(1,i+1))/(c%z(i+1)-c%z(i))
       if(grad<=0)return
       short=min(short,beta/(slope*grad))
       long=max(long,beta/(slope*grad))
    end do
    if(j==0)return
    h=c%z(j+1)-c%z(j)
    t=(c%q(1,j)-pc)/(c%q(1,j)-c%q(1,j+1))
    x=c%z(j)+t*h
    length=tau_c(1)*((1-t)*c%q(3,j)+t*c%q(3,j+1))
    if(length<=0)return
    step=min(h,hypot(length,short/100)/64)
    span=max(3000*length,2.5d0*long)
    allocate(w(100000,-1:1))
    do side=-1,1,2
       reach=max(8*h,span+2*h)
       if(c%j>0)then
          dist=side*(c%z(c%j)-x)
          if(dist>0)reach=min(reach,dist)
       end if
       reach=min(reach,.4d0*merge(x-z0,zn-x,side<0))
       i=merge(j,j+1,side<0)
       do while(side*(c%z(i)-x)<reach)
          i=i+side
       end do
       join(side)=i
       edge=abs(c%z(i)-x)
       pos(0)=0
       density(0)=0
       dr=step*.001d0
       spacing0=step
       do i=1,20000
          dist=dr*(edge/dr)**((i-1)/19999.d0)
          pos(i)=dist
          spacing1=min(h,hypot(step,.00125d0*dist)+.15d0*max(0.d0,dist-span))
          density(i)=density(i-1)+2*(dist-pos(i-1))/(spacing0+spacing1)
          spacing0=spacing1
       end do
       n=ceiling(density(20000))
       if(n>size(w,1))return
       count_side(side)=n-1
       l=1
       do i=1,n-1
          t=density(20000)*i/n
          do while(density(l)<t)
             l=l+1
          end do
          w(i,side)=x+side*(pos(l-1)+(pos(l)-pos(l-1))*(t-density(l-1))/(density(l)-density(l-1)))
       end do
    end do
    n=count_side(-1)
    m=count_side(1)
    grid=[c%z(:join(-1)),w(n:1:-1,-1),x,w(:m,1),c%z(join(1):)]
    if(any(grid(2:)<=grid(:size(grid)-1)))return
    j=c%j
    call remap(c,grid)
    if(j/=0.and.c%j==0)return
    c%k=join(-1)+n+1
    c%pc=pc
    write(*,*)'Crystal transition: pressure and central spacing',pc,step
    call newton(c,ok)
  end subroutine
  logical function admissible(c)
    type(column)::c
    integer::i
    real(dp)::f(nv),s(nv),m,gas,flow
    admissible=.false.
    if(c%z(1)/=z0.or.c%z(c%n)/=zn.or.any(c%z(2:)<=c%z(:c%n-1)))return
    if(.not.all(ieee_is_finite(c%q)).or.minval(c%q(:2,:))<p_out-1.d-5)return
    if(c%k>0)then
       if(abs(c%q(1,c%k)-c%pc)>1.d-4)return
    end if
    do i=1,c%n
       gas=sum(c%q(idx_alfa_first:idx_alfa_last,i))
       if(gas>=1)return
       if(explosive_flag.and.(c%j==0.or.i<c%j).and.gas>=frag_thr)return
       if(i==c%j.and.abs(gas-frag_thr)>1.d-9)return
       call node(c%z(i),c%q(:,i),c%j>0.and.i>c%j,f,s,m)
       if(i==1)flow=f(1)
       if(.not.ieee_is_finite(m).or..not.(abs(f(1)/flow-1)<1.d-9))return
       if(i<c%n.and.m>=1)return
    end do
    if(c%sonic)then
       if(abs(m-1)>1.d-9)return
    else
       if(m>=1.or.abs(c%q(1,c%n)-p_out)>1.d-4)return
    end if
    admissible=.true.
  end function

  subroutine background_mesh(c,ok)
    type(column)::c,seed
    logical::ok,previous
    integer::level,n
    real(dp)::values(6),old(6),err,ma,f(nv),s(nv)
    seed=c
    previous=.false.
    level=1
    do while(level<=16)
       c=seed
       call mesh(c,level)
       n=c%n
       call newton(c,ok)
       flush(6)
       if(ok)ok=admissible(c)
       if(ok)then
          ! Two-gas runs follow the requested spatial and gradient controls.
          if(n_gas==2)return
          call node(z0,c%q(:,1),.false.,f,s,ma)
          values=[c%q(1,n),f(1),c%q(3,1),c%q(3:4,n),0.d0]
          if(c%j>0)values(6)=c%z(c%j)/(zn-z0)
          if(previous)then
             err=max(maxval(abs(values(:5)-old(:5))/max(abs(values(:5)),1.d-30)),abs(values(6)-old(6)))
             write(*,*)'Outer level and change',level,err
             if(err<3.d-4)return
          end if
          old=values
       end if
       previous=ok
       level=2*level
       if(level*seed%n>80000.or.n>40000)exit
    end do
    ok=.false.
  end subroutine
  subroutine save_profile(c)
    type(column)::c
    real(dp)::v(nv),s(nv),f(nv),ma
    integer::i
    zeta_exit=zn
    write(*,*)'Solver: global BDF2'
    call node(zn,c%q(:,c%n),c%j>0,f,s,ma)
    write(*,*)'Outlet residuals (dV/V, dP/P, Mach-1)',c%du_rel,minval(c%q(1:2,c%n))/p_out-1,ma-1
    write(*,*)'Saving solution for V at the inlet',c%q(3,1)
    if(c%j>0)write(*,*)'Fragmentation at z = ',c%z(c%j)
    do i=1,c%n
       v=c%q(:,i)
       call node(c%z(i),v,c%j>0.and.i>c%j,f,s,ma)
       call output_steady(c%z(i),v,radius)
    end do
    write(*,*)'Saved outlet (pressure, Mach)',minval(c%q(:2,c%n)),ma
  end subroutine

  subroutine global_run(done)
    logical,intent(out)::done
    type(column)::c
    real(dp)::saved,lp,lv
    type(column)::background
    done=.false.
    if(.not.shooting.or.method_of_moments_flag.or..not.isothermal.or.lateral_degassing_flag)return
    if(nv/=n_eqns.or.n_cry/=1.or.n_gas<1.or.n_gas>2.or.nv/=7+2*n_gas)return
    if(fragmentation_model/=1.or.total_lithics_flux/=0.or.drag_funct_model/='forchheimer'.or. &
       p_relax_model/='constant'.or.p_out<=0)return
    if(step_tol<=0.or.step_tol>=1)error stop 'Invalid STEP_TOL'
    saved=beta_cap_width
    if(crystallization_model=='Vitturi2010'.and.beta_max(1)>beta0(1).and.saved==0) &
         beta_cap_width=min(1.d-4,beta_max(1)-beta0(1))
    call predict(c,done)
    flush(6)
    if(done)then
       if(c%n<4.or.minval(c%q(:5,:))<=0.or..not.all(ieee_is_finite(c%q)))done=.false.
    end if
    if(done)call background_mesh(c,done)
    if(done)call crystals(c,done)
    if(done.and.c%j>0)then
       background=c
       call match(c,lp,lv,done)
       if(done)done=admissible(c)
       if(done)then
          write(*,*)'Fragmentation: asymptotic',lp,lv
       else
          c=background
          write(*,*)'Fragmentation: local refinement',lp,lv
          call resolve(c,lp,lv,done)
       end if
    end if
    if(done)done=admissible(c)
    if(done)call save_profile(c)
    beta_cap_width=saved
    if(.not.done)then
       frag_eff=0
       call update_radius(z0)
       write(*,*)'Global solution unavailable, recovering with original solver'
    end if
  end subroutine
end module
