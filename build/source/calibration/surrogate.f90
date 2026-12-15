! SUMMA - Structure for Unifying Multiple Modeling Alternatives
! Copyright (C) 2014-2020 NCAR/RAL; University of Saskatchewan; University of Washington
!
! This file is part of SUMMA
!
! For more information see: http://www.ral.ucar.edu/projects/summa
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program. If not, see <http://www.gnu.org/licenses/>.

! **************************************************************************************************
! Gaussian-process surrogate of one objective, for screening candidate trials.
!
! Model-agnostic. Inputs are decision vectors scaled to [0,1] per variable. The objective is replaced
! by standardized normal scores of its ranks, so outliers do not set the fit. The kernel is an
! isotropic squared exponential plus a nugget; the length scale and nugget are picked from a small
! grid by 5-fold cross-validation on the Spearman correlation of the held-out predictions.
! **************************************************************************************************
module surrogate

  USE nr_type, only: i4b, rkind, lgt

  implicit none
  private

  public :: gp_model
  public :: gp_fit
  public :: gp_predict
  public :: sort_index
  public :: min_train

  real(rkind), parameter :: ls_grid(8)    = [0.15_rkind, 0.23_rkind, 0.35_rkind, 0.53_rkind, 0.81_rkind, 1.25_rkind, 1.9_rkind, 3._rkind]
  real(rkind), parameter :: noise_grid(2) = [0.1_rkind, 0.3_rkind]
  integer(i4b), parameter :: nFold = 5
  integer(i4b), parameter :: min_train = 4*nFold   ! fewest trials a fit is attempted on

  type :: gp_model
    real(rkind), allocatable :: z(:,:)       ! training inputs (nVar,nTrain)
    real(rkind), allocatable :: alpha(:)     ! K^-1 y
    real(rkind), allocatable :: chol(:,:)    ! lower Cholesky factor of K
    real(rkind)              :: ls = 0._rkind      ! length scale, in scaled units
    real(rkind)              :: noise = 0._rkind   ! nugget, as a fraction of the signal variance
    real(rkind)              :: cv = 0._rkind      ! cross-validated Spearman correlation of the chosen fit
  end type gp_model

  external :: dpotrf, dpotrs

contains

  ! **************************************************************************************************
  ! Fit the surrogate to objective values y at inputs z; smaller or larger y both work, ranks are kept.
  ! **************************************************************************************************
  subroutine gp_fit(z,y,gp,err,message)
    implicit none
    real(rkind),    intent(in)  :: z(:,:)        ! training inputs (nVar,nTrain)
    real(rkind),    intent(in)  :: y(:)          ! objective at each input
    type(gp_model), intent(out) :: gp
    integer(i4b),   intent(out) :: err
    character(*),   intent(out) :: message
    real(rkind),  allocatable :: s(:),d2(:,:),pred(:)
    real(rkind)  :: score(nFold)
    integer(i4b), allocatable :: fold(:),t(:),v(:)
    integer(i4b) :: n,i,j,iLs,iNoise,iFold
    real(rkind)  :: cv
    type(gp_model) :: part

    err=0
    message='gp_fit/'
    n=size(y)
    if(n < min_train)then
      message=trim(message)//'too few trials to fit a surrogate'
      err=20; return
    endif
    s=normal_scores(y)
    allocate(d2(n,n))
    do j=1,n
      do i=1,n
        d2(i,j)=sum((z(:,i)-z(:,j))**2)
      enddo
    enddo
    fold=[(mod(i-1,nFold)+1,i=1,n)]

    gp%cv=-huge(1._rkind)
    do iLs=1,size(ls_grid)
      do iNoise=1,size(noise_grid)
        do iFold=1,nFold
          t=pack([(i,i=1,n)],fold/=iFold)
          v=pack([(i,i=1,n)],fold==iFold)
          call factor(z(:,t),d2(t,t),s(t),ls_grid(iLs),noise_grid(iNoise),part,err,message)
          if(err/=0) return
          call gp_predict(part,z(:,v),pred)
          score(iFold)=spearman(pred,s(v))
        enddo
        cv=sum(score)/nFold
        if(cv > gp%cv)then
          gp%cv=cv; gp%ls=ls_grid(iLs); gp%noise=noise_grid(iNoise)
        endif
      enddo
    enddo
    cv=gp%cv
    call factor(z,d2,s,gp%ls,gp%noise,gp,err,message)
    gp%cv=cv
  end subroutine gp_fit

  ! **************************************************************************************************
  ! Predicted normal score and its standard deviation at new inputs; larger scores mean larger y.
  ! **************************************************************************************************
  subroutine gp_predict(gp,zNew,mean,sd)
    implicit none
    type(gp_model),           intent(in)  :: gp
    real(rkind),              intent(in)  :: zNew(:,:)   ! (nVar,nNew)
    real(rkind), allocatable, intent(out) :: mean(:)
    real(rkind), allocatable, optional, intent(out) :: sd(:)
    real(rkind), allocatable :: k(:,:),w(:,:)
    integer(i4b) :: i,j,n,info

    n=size(gp%alpha)
    allocate(k(n,size(zNew,2)))
    do j=1,size(zNew,2)
      do i=1,n
        k(i,j)=exp(-0.5_rkind*sum((gp%z(:,i)-zNew(:,j))**2)/gp%ls**2)
      enddo
    enddo
    mean=matmul(gp%alpha,k)
    if(.not.present(sd)) return
    w=k
    call dpotrs('L',n,size(zNew,2),gp%chol,n,w,n,info)
    sd=sqrt(max(1._rkind-sum(k*w,dim=1),0._rkind))
  end subroutine gp_predict

  ! **************************************************************************************************
  ! Stable ascending sort order of a vector (insertion sort; populations are small).
  ! **************************************************************************************************
  function sort_index(v) result(idx)
    implicit none
    real(rkind), intent(in) :: v(:)
    integer(i4b)            :: idx(size(v))
    integer(i4b) :: i,j,t

    idx=[(i,i=1,size(v))]
    do i=2,size(v)
      t=idx(i)
      j=i-1
      do while(j >= 1)
        if(v(idx(j)) <= v(t)) exit
        idx(j+1)=idx(j)
        j=j-1
      enddo
      idx(j+1)=t
    enddo
  end function sort_index

  ! --------------------------------------------------------------------------------------------------
  ! --- PRIVATE HELPER ROUTINES ----------------------------------------------------------------------
  ! --------------------------------------------------------------------------------------------------

  ! **************************************************************************************************
  ! Factor K = exp(-d2/(2 ls^2)) + noise I and solve for alpha, for training scores s.
  ! **************************************************************************************************
  subroutine factor(z,d2,s,ls,noise,gp,err,message)
    implicit none
    real(rkind),    intent(in)    :: z(:,:),d2(:,:),s(:)
    real(rkind),    intent(in)    :: ls,noise
    type(gp_model), intent(inout) :: gp
    integer(i4b),   intent(out)   :: err
    character(*),   intent(inout) :: message
    integer(i4b) :: i,n

    n=size(s)
    gp%z=z; gp%ls=ls; gp%noise=noise
    gp%chol=exp(-0.5_rkind*d2/ls**2)
    do i=1,n
      gp%chol(i,i)=gp%chol(i,i)+noise
    enddo
    call dpotrf('L',n,gp%chol,n,err)
    if(err/=0)then
      message=trim(message)//'surrogate covariance is not positive definite'
      err=20; return
    endif
    gp%alpha=s
    call dpotrs('L',n,1,gp%chol,n,gp%alpha,n,err)
    if(err/=0)then
      message=trim(message)//'unable to solve the surrogate system'
      err=20; return
    endif
  end subroutine factor

  ! **************************************************************************************************
  ! Standardized logit of each value's rank: a monotone, outlier-proof stand-in for normal scores.
  ! **************************************************************************************************
  function normal_scores(y) result(s)
    implicit none
    real(rkind), intent(in) :: y(:)
    real(rkind)             :: s(size(y))
    real(rkind) :: p(size(y))
    integer(i4b) :: n

    n=size(y)
    p=(real(ranks(y),rkind)-0.5_rkind)/n
    s=log(p/(1._rkind-p))
    s=s-sum(s)/n
    s=s/sqrt(sum(s**2)/n)
  end function normal_scores

  ! **************************************************************************************************
  ! Spearman rank correlation of a and b.
  ! **************************************************************************************************
  real(rkind) function spearman(a,b)
    implicit none
    real(rkind), intent(in) :: a(:),b(:)
    real(rkind) :: ra(size(a)),rb(size(b))

    ra=real(ranks(a),rkind); ra=ra-sum(ra)/size(ra)
    rb=real(ranks(b),rkind); rb=rb-sum(rb)/size(rb)
    spearman=0._rkind
    if(all(a==a(1))) return
    spearman=sum(ra*rb)/sqrt(sum(ra**2)*sum(rb**2))
  end function spearman

  ! **************************************************************************************************
  ! Rank of each value, 1 for the smallest; ties broken by position.
  ! **************************************************************************************************
  function ranks(v) result(r)
    implicit none
    real(rkind), intent(in) :: v(:)
    integer(i4b)            :: r(size(v))
    integer(i4b) :: i

    r(sort_index(v))=[(i,i=1,size(v))]
  end function ranks

end module surrogate
