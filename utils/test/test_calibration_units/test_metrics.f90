program test_metrics
 use nr_type,only:rkind,i4b
 use metrics,only:compute_metric,metric_undefined
 use calibration_types,only:calib_info,target_info
 use, intrinsic :: ieee_arithmetic
 implicit none
 type(calib_info) :: calib
 type(target_info) :: target
 real(rkind) :: q(5),s(5),qo(5),so(5),v,ref,lambda,qn,inf,empty(0)
 real(rkind),parameter :: lambdas(7)=[0.2_rkind,0.5_rkind,1._rkind,2._rkind, &
                                     -0.5_rkind,-1._rkind,0._rkind]
 character(4),parameter :: names(6)=[character(4)::'kge','kgep','nse','corr','mae','rmse']
 integer :: i,j,err,referr,checks
 character(1024) :: message,refmessage
 checks=0
 q=[0.01_rkind,0.2_rkind,1._rkind,2._rkind,10._rkind]
 s=[0.02_rkind,0.15_rkind,0.9_rkind,2.2_rkind,9._rkind]
 qn=ieee_value(0._rkind,ieee_quiet_nan)
 inf=ieee_value(0._rkind,ieee_positive_inf)
 call check(calib%lambda==0.25_rkind,'calibration default is 0.25')
 call check(target%lambda==0.25_rkind,'target default is 0.25')
 call compute_metric(q,s,'nse','boxcox',v,err=err,message=message)
 call check(err==20,'Box-Cox without lambda is a configuration error')
 call compute_metric(q,s,'nse','power',v,err=err,message=message)
 call check(err==20,'power without lambda is a configuration error')
 do i=1,size(names)
   ! Exact regression against the old arithmetic, including a zero-flow case.
   do j=1,2
     qo=q; so=s
     if(j==2)then
       qo(1)=0._rkind; so(1)=0._rkind
     endif
     call compute_metric(qo,so,trim(names(i)),'boxcox',v,lambda=0.25_rkind,err=err,message=message)
     call check(err==0,'default exponent is valid')
     qo=(qo**0.25_rkind-1._rkind)/0.25_rkind
     so=(so**0.25_rkind-1._rkind)/0.25_rkind
     call compute_metric(qo,so,trim(names(i)),'none',ref,err=referr,message=refmessage)
     call check(referr==0 .and. v==ref,'default equals historical Box-Cox expression exactly')
   enddo
   do j=1,size(lambdas)
     lambda=lambdas(j)
     if(lambda==0._rkind)then
       qo=log(q); so=log(s)
     else
       qo=(q**lambda-1._rkind)/lambda
       so=(s**lambda-1._rkind)/lambda
     endif
     call compute_metric(qo,so,trim(names(i)),'none',ref,err=referr,message=refmessage)
     call compute_metric(q,s,trim(names(i)),'boxcox',v,lambda=lambda,err=err,message=message)
     call check(err==0 .and. referr==0,'custom exponent gives valid metric')
     call check(abs(v-ref)<2.e-13_rkind*max(1._rkind,abs(ref)),'custom exponent matches direct formula')
   enddo
 enddo
 ! Near-zero exponents must approach unshifted log, without cancellation.
 do j=1,2
   lambda=1.e-12_rkind
   if(j==2) lambda=-lambda
   call compute_metric(log(q),log(s),'nse','none',ref,err=referr,message=refmessage)
   call compute_metric(q,s,'nse','boxcox',v,lambda=lambda,err=err,message=message)
   call check(err==0 .and. abs(v-ref)<1.e-11_rkind,'stable near-zero exponent')
 enddo
 call compute_metric([0._rkind,1._rkind],[1._rkind,4._rkind],'mae','boxcox',v,lambda=0.5_rkind,err=err, &
                     message=message)
 call check(err==0 .and. v==2._rkind,'zero values allowed for positive lambda')
 call compute_metric(q,s,'mae','boxcox',v,lambda=0._rkind,err=err,message=message)
 call compute_metric(q,s,'mae','log',ref,err=referr,message=refmessage)
 call check(err==0 .and. referr==0 .and. abs(v-ref)>1.e-4_rkind,'unshifted lambda=0 differs from legacy shifted log')
 do j=1,2
   lambda=0._rkind
   if(j==2) lambda=-0.5_rkind
   call compute_metric([0._rkind,1._rkind],[1._rkind,2._rkind],'mae','boxcox',v,lambda=lambda,err=err, &
                       message=message)
   call check(err==metric_undefined .and. ieee_is_nan(v),'zero invalid for nonpositive lambda')
 enddo
 call compute_metric([-1._rkind,1._rkind],[1._rkind,2._rkind],'mae','boxcox',v,lambda=2._rkind,err=err, &
                     message=message)
 call check(err==metric_undefined,'negative inputs rejected even for integer lambda')
 call compute_metric(q,s,'mae','boxcox',v,lambda=qn,err=err,message=message)
 call check(err==20 .and. ieee_is_nan(v),'NaN lambda is a configuration error')
 call compute_metric(q,s,'mae','boxcox',v,lambda=inf,err=err,message=message)
 call check(err==20,'positive infinite lambda rejected')
 call compute_metric(q,s,'mae','boxcox',v,lambda=-inf,err=err,message=message)
 call check(err==20,'negative infinite lambda rejected')
 call compute_metric(empty,empty,'mae','boxcox',v,lambda=qn,err=err,message=message)
 call check(err==20,'bad lambda not hidden by empty data')
 call compute_metric(empty,empty,'mae','boxcox',v,lambda=0.5_rkind,err=err,message=message)
 call check(err==metric_undefined,'empty valid configuration remains an undefined metric')
 call compute_metric(q,s,'nse','none',v,lambda=-0.7_rkind,err=err,message=message)
 call compute_metric(q,s,'nse','none',ref,err=referr,message=refmessage)
 call check(err==0 .and. v==ref,'lambda does not affect non-Box-Cox transformations')
 call compute_metric([1.e300_rkind],[1._rkind],'mae','boxcox',v,lambda=2._rkind,err=err,message=message)
 call check(err==metric_undefined,'power overflow is reported without an FPE')
 call compute_metric([1.e300_rkind],[1._rkind],'mae','boxcox',v,lambda=huge(1._rkind),err=err, &
                     message=message)
 call check(err==metric_undefined,'lambda*log(Q) overflow is guarded')
 call compute_metric([0._rkind],[1._rkind],'mae','boxcox',v,lambda=1.e-310_rkind,err=err,message=message)
 call check(err==metric_undefined,'zero-flow reciprocal overflow is guarded')
 call compute_metric([1.e300_rkind],[1._rkind],'mae','boxcox',v,lambda=-huge(1._rkind),err=err, &
                     message=message)
 call check(err==0 .and. ieee_is_finite(v),'extreme negative exponent avoids spurious overflow')
 call compute_metric([exp(7.1_rkind)],[1._rkind],'mae','boxcox',v,lambda=100._rkind,err=err, &
                     message=message)
 ref=exp(710._rkind-log(100._rkind))-0.01_rkind
 call check(err==0 .and. abs(v/ref-1._rkind)<1.e-12_rkind,'scaled result survives intermediate power overflow')
 call undefined_metrics()
 write(*,'(A,I0,A)') 'PASS: metrics, KGE correlation, Box-Cox and power exponents, undefined results (',checks,' assertions).'
contains
 subroutine check(ok,label)
 logical,intent(in) :: ok
 character(*),intent(in) :: label
 checks=checks+1
 if(.not.ok)then
   write(*,'(A)') 'FAIL: '//label//' '//trim(message)
   stop 1
 endif
 end subroutine

! Metric formulas and undefined (NaN) results.
 subroutine undefined_metrics()
 real(rkind) :: q(5),s(5),v,expected,eps,zero(0)
 integer :: err
 q=[0._rkind,0.1_rkind,1._rkind,2._rkind,4._rkind]
 s=[0.01_rkind,0.2_rkind,0.8_rkind,2.2_rkind,3.8_rkind]
 qn=ieee_value(0._rkind,ieee_quiet_nan)
 inf=ieee_value(0._rkind,ieee_positive_inf)
 call compute_metric(q,q,'kge','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-1._rkind)<1.e-14_rkind,'perfect KGE')
call kge_formulas(q,s)
 call compute_metric([1._rkind,2._rkind,3._rkind,4._rkind],[4._rkind,3._rkind,2._rkind,1._rkind],'kge','none',v,err=err,message=message)
 call check(err==0 .and. abs(v+1._rkind)<1.e-14_rkind,'anticorrelated KGE is -1 (r = -1, alpha = beta = 1)')
 call compute_metric([1._rkind,2._rkind,3._rkind,4._rkind],[4._rkind,3._rkind,2._rkind,1._rkind],'kgep','none',v,err=err,message=message)
 call check(err==0 .and. abs(v+1._rkind)<1.e-14_rkind,'anticorrelated KGE'' is -1')
 call compute_metric(q,2._rkind*q,'kge','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-(1._rkind-sqrt(2._rkind)))<1.e-14_rkind,'doubled flow: KGE sees alpha and beta of 2')
 call compute_metric(q,2._rkind*q,'kgep','none',v,err=err,message=message)
 call check(err==0 .and. abs(v)<1.e-14_rkind,'doubled flow: KGE'' sees only beta of 2')
 call compute_metric(q,2._rkind*q+1._rkind,'corr','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-1._rkind)<1.e-14_rkind,'scaled and shifted flow: correlation is 1')
 call compute_metric([1._rkind,2._rkind,3._rkind,4._rkind],[4._rkind,3._rkind,2._rkind,1._rkind],'corr','none',v,err=err,message=message)
 call check(err==0 .and. abs(v+1._rkind)<1.e-14_rkind,'anticorrelated correlation is -1')
 call compute_metric([-1._rkind,0._rkind,1._rkind],[0._rkind,1._rkind,3._rkind],'corr','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-9._rkind/sqrt(84._rkind))<1.e-14_rkind,'zero observed mean is valid for correlation')
 call compute_metric(q,s,'nse','log',v,err=err,message=message)
 eps=sum(q)/(100*size(q))
 expected=1._rkind-sum((log(q+eps)-log(s+eps))**2)/ &
         sum((log(q+eps)-sum(log(q+eps))/size(q))**2)
 call check(err==0 .and. abs(v-expected)<1.e-14_rkind,'NSE-log formula/epsilon')
 call compute_metric([2._rkind],[1._rkind],'mae','none',v,err=err,message=message)
 call check(err==0 .and. v==1._rkind,'single-pair MAE is valid')
 call compute_metric([2._rkind],[1._rkind],'rmse','none',v,err=err,message=message)
 call check(err==0 .and. v==1._rkind,'single-pair RMSE is valid')
 call compute_metric([1._rkind,qn,2._rkind],[1._rkind,5._rkind,3._rkind],'mae','none',v,err=err,message=message)
 call check(err==0 .and. v==0.5_rkind,'finite-pair mask is preserved')
 call undefined([1._rkind],[1._rkind],'nse','none','one-pair efficiency')
 call undefined([0._rkind,0._rkind],[0._rkind,0._rkind],'nse','log','zero-flow log')
 call undefined(q,[-1._rkind,0.1_rkind,1._rkind,2._rkind,4._rkind], &
                'nse','log','nonpositive log argument')
 call undefined([2._rkind,2._rkind],[1._rkind,2._rkind],'nse','none','constant observed NSE')
 call undefined(spread(0.1_rkind,1,7),spread(0.2_rkind,1,7),'kge','none','constant rounding case')
 call undefined(q,spread(1._rkind,1,5),'kge','none','constant simulated KGE')
 call undefined([-1._rkind,1._rkind],[0._rkind,2._rkind],'kge','none','zero observed mean')
 call undefined([1._rkind,2._rkind],[-1._rkind,1._rkind],'kgep','none','zero simulated mean')
 call undefined(q,spread(1._rkind,1,5),'corr','none','constant simulated correlation')
 call undefined(spread(1._rkind,1,5),q,'corr','none','constant observed correlation')
 call undefined([1._rkind],[1._rkind],'corr','none','one-pair correlation')
 call undefined([qn,qn],[1._rkind,2._rkind],'mae','none','no finite pairs')
 call undefined(zero,zero,'nse','log','empty vectors')
 call undefined([-1._rkind,1._rkind],[1._rkind,2._rkind],'mae','boxcox','negative Box-Cox',0.25_rkind)
 call undefined([-1._rkind,1._rkind],[1._rkind,2._rkind],'mae','power','fractional negative base',0.5_rkind)
 call undefined([0._rkind,0._rkind],[0._rkind,0._rkind],'mae','power','reciprocal zero',-1._rkind)
 call compute_metric(q,q,'mae','typo',v,err=err,message=message)
 call check(err==20,'bad transformation is a configuration error')
 call compute_metric(zero,zero,'nse','typo',v,err=err,message=message)
 call check(err==20,'bad transformation not hidden by missing pairs')
 call compute_metric(zero,zero,'typo','none',v,err=err,message=message)
 call check(err==20,'bad metric not hidden by missing pairs')
 call compute_metric(q,q(1:4),'nse','none',v,err=err,message=message)
 call check(err==20,'dimension mismatch is a configuration error')
 call compute_metric(q,q,'nse','power',v,lambda=qn,err=err,message=message)
 call check(err==20,'NaN power exponent rejected')
 call compute_metric(q,q,'nse','power',v,lambda=0._rkind,err=err,message=message)
 call check(err==20,'zero power exponent rejected')
 call compute_metric([-1._rkind,1._rkind],[-2._rkind,2._rkind],'mae','power',v,lambda=2._rkind,err=err,message=message)
 call check(err==0 .and. v==3._rkind,'integer power accepts negative arguments')
 call compute_metric(sqrt(q),sqrt(s),'nse','none',expected,err=err,message=message)
 call compute_metric(q,s,'nse','power',v,lambda=0.5_rkind,err=err,message=message)
 call check(err==0 .and. abs(v-expected)<1.e-14_rkind,'positive power is Q**lambda, no offset')
 eps=sum(q)/(100*size(q))
 call compute_metric((q+eps)**(-0.5_rkind),(s+eps)**(-0.5_rkind),'nse','none',expected,err=err,message=message)
 call compute_metric(q,s,'nse','power',v,lambda=-0.5_rkind,err=err,message=message)
 call check(err==0 .and. abs(v-expected)<1.e-14_rkind,'negative power offsets by mean(Q)/100')
 end subroutine undefined_metrics

 ! KGE and KGE' against direct formulas: sample standard deviations and Pearson r.
 subroutine kge_formulas(obs,sim)
 real(rkind),intent(in) :: obs(:),sim(:)
 real(rkind) :: mo,ms,so_,ss,r,v,expected
 integer :: err,n
 n=size(obs)
 mo=sum(obs)/n; ms=sum(sim)/n
 so_=sqrt(sum((obs-mo)**2)/(n-1)); ss=sqrt(sum((sim-ms)**2)/(n-1))
 r=sum((obs-mo)*(sim-ms))/((n-1)*so_*ss)
 call check(r>0.99_rkind .and. r<1._rkind,'test series are correlated but not perfectly')
 expected=1._rkind-sqrt((r-1._rkind)**2+(ss/so_-1._rkind)**2+(ms/mo-1._rkind)**2)
 call compute_metric(obs,sim,'kge','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-expected)<1.e-14_rkind,'KGE formula')
 expected=1._rkind-sqrt((r-1._rkind)**2+((ss/ms)/(so_/mo)-1._rkind)**2+(ms/mo-1._rkind)**2)
 call compute_metric(obs,sim,'kgep','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-expected)<1.e-14_rkind,'KGE'' formula')
 call compute_metric(obs,sim,'corr','none',v,err=err,message=message)
 call check(err==0 .and. abs(v-r)<1.e-14_rkind,'correlation formula')
 end subroutine kge_formulas

 subroutine undefined(obs,sim,metric,transform,label,lam)
 real(rkind),intent(in) :: obs(:),sim(:)
 character(*),intent(in) :: metric,transform,label
 real(rkind),optional,intent(in) :: lam
 real(rkind) :: v
 integer :: err
 call compute_metric(obs,sim,metric,transform,v,lambda=lam,err=err,message=message)
 call check(err==metric_undefined,trim(label)//' status')
 call check(ieee_is_nan(v),trim(label)//' NaN')
 end subroutine undefined
end program
