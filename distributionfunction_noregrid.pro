@DF_correction.pro
@invertfunction.pro

pro newphigrid,phi,newphi,newlogphi

; Regrid the function phi to be equally spaced in logphi between the
; original max and min values. 

npoints=n_elements(phi)

if (phi[0] lt 0) then begin
   print,'PROBLEM: phi[0] < 0 !'
   print,'Cannot take log of negative number!'
   print,'Did you remember to set phi = -potential?'
endif

logqmax=alog(phi[0])
logqmin=alog(phi[npoints-1])
newlogphi=logqmin+findgen(npoints)*(logqmax-logqmin)/double(npoints-1)
newphi=exp(newlogphi)
;newphi=newphi(reverse(sort(newphi)))
end


pro distributionfunction,rho,phi,newlogrho,newlogphi,df,r,raniso,$
                         alpha,beta,gamma,rvir,mofr,c,rdecay,rhonorm,$
                         totmass,deriv1,deriv2,plot=plot,fit=fit
                         
                         
openw,11,'before_regrid.dat'
for ii=0L,n_elements(r)-1 do begin
   printf,11,r[ii],rho[ii],phi[ii]
endfor
close,11

;newphigrid,phi,newphi,newlogphi
newphi=reverse(phi)
newlogphi=alog(phi)
;invertfunction,r,phi,newphi,newr;,/plot
newr=reverse(r)

; newr and newphi have their array orders reversed from r and phi,
; respectively.

logphi=alog(phi)

rhoQ = rho * (1 + r^2 / raniso^2) ; see directly below Kaz equation 7.
logrhoQ=alog(rhoQ)

invertfunction,logrhoQ,r,newr,newlogrhoQ;,/plot
newrhoQ=exp(newlogrhoQ)

invertfunction,mofr,r,newr,new_mofr;,/plot


; ********* SEVERAL OPTIONS FOR CALCULATING DERIVATIVES ***********************

;test_derivs,newphi,newrhoQ,deriv1,deriv2
;derivs,alpha,beta,gamma,rvir,raniso,newr,new_mofr,rhonorm,c,rdecay,newrhoQ,deriv1,deriv2,newphi,$
;       /plot
;plummer_derivs,rhonorm,raniso,rhoQ,newphi,deriv1,deriv2
;model_derivs,newr,rhonorm,raniso,newrhoQ,newphi,new_mofr,alpha,beta,gamma,deriv1,deriv2,$
;             /skipconfirm,/forcegen
kaz_derivs,newr,alpha,beta,gamma,newrhoQ,new_mofr,deriv2,/plot

; *****************************************************************************

Q = newphi
logpsi = newlogphi
;dlogpsi = logpsi[1] - logpsi[0]
dlogpsi = logpsi - shift(logpsi,-1)
dlogpsi[n_elements(dlogpsi)-1] = dlogpsi[n_elements(dlogpsi)-2]

n = n_elements(newphi)
df = dblarr(n)
df_plum=df

Qmin = min(Q)
make_hypergeom,alpha,beta,gamma,hyp2x,F2,hyp4x,F4

print,''
print,'Constructing distribution function...'

;if ( (alpha eq 1) and (beta eq 4) and (gamma eq 1) ) then begin
;   print,'Using analytic Hernquist distribution function.'
;   hern_dist,Q,totmass,raniso,df
;endif else begin
;stop
   for i=1L,n-1 do begin
      if (i mod 100 eq 0) then print,i,' of '+strcompress(n,/remove_all)
      
      d2 = deriv2[0:i-1]
      diff = Q[i] - newphi[0:i-1]
      for j=1L,i-1 do begin     ; trapezoidal rule integration
         df[i]=df[i]+(d2[j]/sqrt(diff[j])*Q[j] $
                      +d2[j-1]/sqrt(diff[j-1])*Q[j-1])/2.d0*dlogpsi[j]
      endfor
      df[i]=df[i]+(deriv2[i]+deriv2[i-1])*sqrt(Q[i]-Q[i-1])
;      df_plum[i] = df[i]
;      DF_correction,rhonorm,totmass,beta,raniso,Qmin,Q[i],hyp2x,F2,hyp4x,F4,correction,$
;                    plum_correct ;,/verbose    
;      df[i]=df[i]+correction
;      df_plum[i] = df_plum[i] + plum_correct
      if not finite(df[i]) then begin
         print,'DF not finite!'
         stop
      endif
      if (df[i] lt 0.0) then begin
         print,'DF less than zero!'
         stop
      endif
      ;if i gt 1 then begin
      ;   if df[i] lt df[i-1] then stop
      ;endif
   endfor
   
   DF_correction,rhonorm,totmass,beta,raniso,Qmin,Qmin,hyp2x,F2,hyp4x,F4,DF0,DFPLUM0
   df[0] = DF0
   df[0] = 0.1*df[1]
   df_plum[0] = 1.14286*rhonorm*(16.d0*Q[0]^(7./2.))
   
   df = df * 1 / (sqrt(8.d0) * !dpi^2)
   df_plum = df_plum * 1 / (sqrt(8.d0) * !dpi^2)
   
   if keyword_set(fit) then fit_df,q,df
;   df = smooth(df,10,/nan,/edge_truncate)
;endelse


CHECK:
print,''
print,'Check if distribution function is monotonic.'
is_mono,df,bad

;if (bad eq 2) then begin
;   print,'Sorting distribution function.'
;   sortdf = sort(df)
;   df = df[sortdf]
;   goto,CHECK
;endif

print,'Finished.'
print,''

if (keyword_set(plot)) then begin
   window,1,xsi=1000,ysi=1000
   maxq=max(q)
   minq=min(q)
   theo_df=3./(7.*!dpi^3)*(2.*q)^(7./2.)
   !p.multi=[0,2,2]
   plot,newphi,df,psym=4,title='Distribution Function',xtitle='q',ytitle='df',charsize=1.5,/ylog
   oplot,newphi,theo_df,color='0000FF'x,thick=3
   oplot,newphi,df_plum,color='FFFF00'x,thick=2

   plot,newphi,df,psym=4,title='Distribution Function',xtitle='q',ytitle='df',charsize=1.5
   oplot,newphi,theo_df,color='0000FF'x,thick=3
   oplot,newphi,df_plum,color='FFFF00'x,thick=2

   plot,newphi,df,psym=4,title='Distribution Function (high end)',xtitle='q',ytitle='df',charsize=1.5,$
        xra=[.99*maxq,1.001*maxq]
   oplot,newphi,theo_df,color='0000FF'x
   oplot,newphi,df_plum,color='FFFF00'x,psym=5,symsize=1.5

   plot,[0,newphi],[0,df],psym=4,title='Distribution Function (low end)',xtitle='q',ytitle='df',charsize=1.5,$
        xra=[.995*minq,1.01*minq],xstyle=1
   oplot,newphi,theo_df,color='0000FF'x
   oplot,newphi,df_plum,color='FFFF00'x,psym=5,symsize=1.5

   !p.multi=[0,1,1]
endif

openw,2,'distfunc.dat'
for i=0L,n_elements(q)-1 do printf,2,format='(e21.13,e21.13)',df[i],q[i]
close,2

N = n_elements(df)
newq = dindgen(N)/(N-1.) * (max(q) - min(q)) + min(q)
invertfunction,df,q,newq,newdf

openw,3,'distfunc_inv.dat'
for i=0L,n_elements(newq)-1 do printf,3,format='(e21.13,e21.13)',newdf[i],newq[i]
close,3

;; This may be dangerous - we're redefining q and df as newq
;;                         and newdf.  The point is to see if
;;                         regridding AFTER the creation of distfunc
;;                         will actually produce equilibrium results.

q = newq
df = newdf
newlogphi = alog(q)

plotdf,'distfunc.dat',zoomy=[1.d-40,1.d30],compare='distfunc_inv.dat',/ylog
;newlogphi = reverse(newlogphi)  ;; for whatever reason, particleload will look for this in
;                                ;; reverse order.

stop
end




pro fit_df,q,df

  q_orig = q
  df_orig = df

  percentlow = 0.15

  ;; Assume the lowest 30% of the df follows a polynomial function
  ;; (probably a power law)

  minlogQ = min(alog10(Q))

  low = where( (-minlogQ + alog10(Q)) lt percentlow*max(-minlogQ+alog10(Q)), nlow )
  print,'DF points isolated after low cut:',nlow
  thisq_1 = Q[low]
  thisdf_1 = df[low]

  ;; Isolate section of remaining df which is greater than zero.
  
  gt0 = where(thisdf_1 gt 0,ngt0)
  print,'DF points isolated after zero cut:',ngt0
  thisq_2 = thisq_1[gt0]
  thisdf_2 = thisdf_1[gt0]
  
  ;; Isolate section of remaining df which is monotonic.

  diff = shift(thisdf_2,-1)-thisdf_2
  mono = where(diff gt 0,nmono)
  print,'DF points isolated after mono cut:',nmono
  thisq_3 = thisq_2[mono]
  thisdf_3 = thisdf_2[mono]

  plot,q,df,/xlog,xra=[1.d-5,1.d-2],psym=4,yra=[1.d-50,1.d-7],/ylog,ystyle=1
  oplot,thisq_3,thisdf_3,psym=4,color='0000FF'x

  xlo = thisq_3
  ylo_orig = thisdf_3
  ylo = alog10(ylo_orig)
  
  get_b,xlo,ylo,b,m
  A = [b,m,1,0,0]
  fitA = [1,1,1,0,0]

  weights = 1./xlo
  ylofit = curvefit(xlo,ylo,weights,A,sigma,fitA=fitA,FUNCTION_NAME='polynom',chisq=chisq,$
                    iter=10000L,itmax=10000L,tol=1.d-50)
  
  Anum = n_elements(A)
  
  BB = A
  Bnum = Anum
  bchi = chisq
  
  print,''
  print,'Lower Fit:'
  for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
  print,'Lower fit Chisq / DOF = ',chisq
  print,''

  df[low] = 10^(A[0] + A[1]*Q[low]^(A[2]) + A[3]*(1/Q[low])^(A[4]))
  df = smooth(df,5,/nan,/edge_truncate)
  oplot,q,df,color='00FF00'x
  print,'1 to accept fitted changes.  0 to reject fit:'
  read,fit

  if fit eq 0 then begin
     q = q_orig
     df = df_orig
  endif else if fit ne 1 and fit ne 0 then begin
     print,'Not a valid answer.  Rejecting fit.'
     q = q_orig
     df = df_orig
  endif

end
