pro newphigrid,phi,newphi,newlogphi

; Regrid the function phi to be equally spaced in logphi between the
; original                              
; max and min values.                                                                                      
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
  alpha,beta,gamma,rvir,mofr,c,rdecay,rhonorm,totmass,plot=plot

newphigrid,phi,newphi,newlogphi
invertfunction,r,phi,newphi,newr;,/plot
logphi=alog(phi)

rhoQ = rho * (1 + r^2 / raniso^2) ; see directly below Kaz equation 7.
logrhoQ=alog(rhoQ)

invertfunction,logrhoQ,r,newr,newlogrhoQ;,/plot
newrhoQ=exp(newlogrhoQ)

invertfunction,mofr,r,newr,new_mofr;,/plot

;derivs,alpha,beta,gamma,rvir,raniso,newr,new_mofr,rhonorm,c,rdecay,newrhoQ,deriv1,deriv2,newphi
plummer_derivs,rhonorm,rhoQ,newphi,deriv1,deriv2
Q = newphi
logpsi = newlogphi
dlogpsi = logpsi[1] - logpsi[0]

n = n_elements(newphi)
df = dblarr(n)
df_plum=dblarr(n)

Qmin = min(Q)
make_hypergeom,beta,hyp2x,F2,hyp4x,F4

print,''
print,'Constructing distribution function...'

for i=1L,n-1 do begin
   if (i mod 100 eq 0) then print,i,' of '+strcompress(n,/remove_all)

   d2 = deriv2[0:i-1]
   diff = Q[i] - newphi[0:i-1]
   for j=1L,i-1 do begin ; trapezoidal rule integration
      df[i]=df[i]+(d2[j]/sqrt(diff[j])*Q[j] $
                   +d2[j-1]/sqrt(diff[j-1])*Q[j-1])/2.d0*dlogpsi
   endfor
    df[i]=df[i]+(deriv2[i]+deriv2[i-1])*sqrt(Q[i]-Q[i-1])
    DF_correction,rhonorm,totmass,beta,raniso,Qmin,Q[i],hyp2x,F2,hyp4x,F4,correction,plum_correct;,/verbose
    df_plum[i] = df[i]

    df[i]=df[i]+correction
    df_plum[i]=df_plum[i]+1.14286*rhonorm*(16.d0*Q[i]^(7./2.)-sqrt(Q[i]-Qmin)*(16*Q[i]^3+8*Q[i]^2*Qmin+6*Q[i]*Qmin^2+5*Qmin^3))
endfor

DF_correction,rhonorm,totmass,beta,raniso,Qmin,Qmin,hyp2x,F2,hyp4x,F4,DF0,DFPLUM0
df[0] = DF0
df_plum[0] = 1.14286*rhonorm*(16.d0*Q[0]^(7./2.))

df = df * 1 / (sqrt(8.d0) * !dpi^2)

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
   oplot,newphi,df_plum,color='FFFF00'x,psym=5

   plot,[0,newphi],[0,df],psym=4,title='Distribution Function (low end)',xtitle='q',ytitle='df',charsize=1.5,$
        xra=[.99*minq,1.01*minq]
   oplot,newphi,theo_df,color='0000FF'x
   oplot,newphi,df_plum,color='FFFF00'x,psym=5

   !p.multi=[0,1,1]
endif


;crash
end

