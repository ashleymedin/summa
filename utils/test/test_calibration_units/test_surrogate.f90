! Gaussian-process surrogate: ranks a smooth objective out of sample, and its uncertainty grows away from the data.
program test_surrogate
  use test_support
  use surrogate, only: gp_model,gp_fit,gp_predict,sort_index
  implicit none
  integer(i4b), parameter :: nVar=6, nTrain=300, nNew=300
  real(rkind) :: z(nVar,nTrain),y(nTrain),zNew(nVar,nNew),yNew(nNew),noise(nTrain)
  real(rkind), allocatable :: mean(:),sd(:)
  type(gp_model) :: gp
  integer, allocatable :: seed(:)
  integer(i4b) :: err,i
  character(len=1024) :: message

  call random_seed(size=i)
  allocate(seed(i))
  seed=307
  call random_seed(put=seed)

  call random_number(z)
  call random_number(zNew)
  call random_number(noise)
  y=objective(z)+0.01_rkind*(noise-0.5_rkind)
  yNew=objective(zNew)

  call gp_fit(z,y,gp,err,message)
  call require(err==0,'surrogate fit: '//trim(message))
  call require(gp%cv>0.8_rkind,'cross-validated Spearman above 0.8 on a smooth objective')

  call gp_predict(gp,zNew,mean,sd)
  call require(spearman(mean,yNew)>0.8_rkind,'out-of-sample Spearman above 0.8')

  call gp_predict(gp,z(:,1:5),mean,sd)
  call require(all(sd<0.5_rkind),'uncertainty small at training points')
  call gp_predict(gp,spread([3._rkind,3._rkind,3._rkind,3._rkind,3._rkind,3._rkind],2,1),mean,sd)
  call require(sd(1)>0.99_rkind,'uncertainty near the prior far from the data')

  call gp_fit(z(:,1:19),y(1:19),gp,err,message)
  call require(err/=0,'too few trials refused')

  print '(A)', 'test_surrogate passed'

contains

  pure function objective(x) result(f)
    real(rkind), intent(in) :: x(:,:)
    real(rkind) :: f(size(x,2))
    f=sum((x-0.3_rkind)**2,dim=1)
  end function objective

  real(rkind) function spearman(a,b)
    real(rkind), intent(in) :: a(:),b(:)
    real(rkind) :: ra(size(a)),rb(size(b))
    integer(i4b) :: k
    ra(sort_index(a))=[(real(k,rkind),k=1,size(a))]; ra=ra-sum(ra)/size(ra)
    rb(sort_index(b))=[(real(k,rkind),k=1,size(b))]; rb=rb-sum(rb)/size(rb)
    spearman=sum(ra*rb)/sqrt(sum(ra**2)*sum(rb**2))
  end function spearman

end program test_surrogate
