! select_aligned_months keeps the observations whose interval centres on a scored month.
program test_alignment
  use nr_type, only: i4b,rkind
  use timeseries_alignment, only: select_aligned_months
  use test_support, only: require,assertions
  implicit none
  real(rkind), allocatable :: time(:),bounds(:,:),sim(:),obs(:)
  integer(i4b), allocatable :: nSteps(:)
  integer(i4b) :: err,i,n
  character(len=256) :: message

  ! daily values dated at the day's end, days since 2018-01-01: the interval [i-1,i] is day i
  n=365
  time=[(real(i,rkind),i=1,n)]
  allocate(bounds(2,n)); bounds(1,:)=time-1._rkind; bounds(2,:)=time
  obs=time; sim=10._rkind*time; nSteps=[(i,i=1,n)]
  call select_aligned_months(time,bounds,nSteps,sim,obs,'days since 2018-01-01',[3,4,5,6,7],err,message)
  call require(err==0,'melt season selects')
  call require(size(time)==31+30+31+30+31,'March to July is 153 days')
  call require(time(1)==60._rkind,'first kept interval starts on 1 March')
  call require(time(size(time))==212._rkind,'last kept interval is 31 July')
  call require(all(bounds(2,:)==time) .and. all(bounds(1,:)==time-1._rkind),'bounds follow their values')
  call require(all(sim==10._rkind*obs) .and. all(nSteps==nint(obs)),'pairs stay paired')

  ! a leap day and the year's edges
  time=[59._rkind,60._rkind,366._rkind]
  bounds=reshape([58._rkind,59._rkind,59._rkind,60._rkind,365._rkind,366._rkind],[2,3])
  obs=time; sim=time; nSteps=[1,1,1]
  call select_aligned_months(time,bounds,nSteps,sim,obs,'days since 2020-01-01 00:00:00',[2],err,message)
  call require(err==0 .and. size(time)==2,'28 and 29 February 2020 are February')
  time=[366._rkind]; bounds=reshape([365._rkind,366._rkind],[2,1]); obs=time; sim=time; nSteps=[1]
  call select_aligned_months(time,bounds,nSteps,sim,obs,'days since 2020-01-01',[12],err,message)
  call require(err==0 .and. size(time)==1,'31 December of a leap year is December')

  ! nothing in the months is an error
  time=[1._rkind,2._rkind]; bounds=reshape([0._rkind,1._rkind,1._rkind,2._rkind],[2,2])
  obs=time; sim=time; nSteps=[1,1]
  call select_aligned_months(time,bounds,nSteps,sim,obs,'days since 2018-01-01',[6],err,message)
  call require(err/=0,'no scored months is an error')

  print '(A,I0,A)', 'test_alignment: ', assertions, ' assertions passed'
end program test_alignment
