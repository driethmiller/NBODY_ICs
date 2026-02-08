@num_derivs

pro model_derivs,r,rhonorm,raniso,rhoQ,psi,mofr,alpha,beta,gamma,rvir,deriv1,deriv2,$
                 forcegen=forcegen,skipconfirm=skipconfirm,plot=plot
print,''

rhofac = double(1+r^(alpha))
anisofac = double(1 + r^2/raniso^2)
rho = double(rhoQ / anisofac)

generic=0
if (keyword_set(forcegen)) then generic=1 ; turn off the model-specific derivatives

; PLUMMER DERIVS ***********************************************************************
if (alpha eq 2 and beta eq 5 and gamma eq 0 and generic eq 0) then begin
   print,'Computing Plummer derivatives...'
   deriv1 = rhonorm*(5*psi^4*(1+(psi^(-2)-1)/raniso^2)-2*psi^2/raniso^2)
   deriv2 = rhonorm*(20*psi^3*(1+(psi^(-2)-1)/raniso^2)-14*psi/raniso^2)

endif else if (alpha eq 1 and beta eq 4 and gamma eq 1 and generic eq 0) then begin
; HERNQUIST DERIVS *********************************************************************

   print,'Computing Hernquist derivatives...'

   hernr = double(2.d0*!dpi*rhonorm/psi - 1.d0)

   B = rhonorm*(2.d0*!dpi*rhonorm)^(-3.d0)
   rhoQ = B * (2.d0*!dpi*rhonorm/psi-1.d0)^(-1.d0)*psi^3.d0 * (1.d0+hernr^2/raniso^2)
   rhoQ = double(rhoQ)
   
   deriv1 = rhoQ*(2.d0*!dpi*rhonorm/(2.d0*!dpi*rhonorm*psi-psi^2.d0) + 3.d0/psi) $
           - B*psi*4.d0*!dpi*rhonorm/raniso^2.d0

   deriv1 = double(deriv1)
   deriv2 = deriv1*(2.d0*!dpi*rhonorm/(2.d0*!dpi*rhonorm*psi-psi^2.d0) + 3.d0/psi) $
            + rhoQ*(2.d0*!dpi*rhonorm*(-1.d0)/(2.d0*!dpi*rhonorm*psi-psi^2.d0)^2.d0*$
                    (2.d0*!dpi*rhonorm-2.d0*psi) -3.d0*psi^(-2.d0)) $
            -B * 4.d0*!dpi*rhonorm/raniso^2.d0

   deriv2 = double(deriv2)
endif else if (alpha eq 1 and beta eq 4 and gamma eq 2 and generic eq 0) then begin
; JAFFE DERIVS *************************************************************************
; see Binney & Tremaine Galactic Dynamics, equation 4-150a-b, rJ = a = 1.

   print,'Computing Jaffe derivatives...'
   deriv1 = rhonorm *( 4*(0.5*exp(2*psi)-exp(psi)+exp(-psi)-0.5*exp(-2*psi))$
                       - 2./raniso^2*(-exp(-psi)+exp(-2*psi)))

   deriv2 = rhonorm *( 4*(exp(2*psi)-exp(psi)-exp(-psi)+exp(-2*psi))$
                       - 2./raniso^2*(exp(-psi)-2*exp(-2*psi)))

endif else begin
; GENERIC DERIVATIVES  **************************************************

   print,'Computing generic derivatives for ',alpha,beta,gamma

   invertfunction_old,psi,r,rvir,psi_rvir

   dpsi1 = -mofr/r^2
   dpsi2 = -(4*!dpi*rho - 2*mofr/r^3.)

   A = ((beta-gamma)/alpha)

   B = -gamma * r^(-1-gamma) * rhofac^(-A) * anisofac $
        +r^(-gamma)*(-A)*rhofac^(-1-A)*alpha*r^(alpha-1)*anisofac $
        +r^(-gamma)*rhofac^(-A)*(2*r/raniso^2)

   deriv1 = rhonorm/dpsi1 * B
;   print,'Polyfitting first derivative.'
;   if keyword_set(skipconfirm) then begin
;      polyfit_deriv,psi,deriv1,gamma,rhonorm,/d1,/skipconfirm
;   endif else polyfit_deriv,psi,deriv1,gamma,rhonorm,/d1
   deriv1 = smooth(deriv1,10,/nan,/edge_truncate)

   check_deriv1 = num_derivs(psi,rhoQ)

   dBdr = -gamma*(-1-gamma)*r^(-2-gamma)*rhofac^(-A)*anisofac $
          -gamma*r^(-1-gamma)*(-A)*rhofac^(-1-A)*alpha*r^(alpha-1)*anisofac $
          -gamma*r^(-1-gamma)*rhofac^(-A)*(2*r/raniso^2) $
          $
          -A*alpha*( (alpha-1-gamma)*r^(alpha-2-gamma)*rhofac^(-1-A)*anisofac $
                     +r^(alpha-1-gamma)*(-1-A)*rhofac^(-A-2)*alpha*r^(alpha-1)*anisofac $
                     +r^(alpha-1-gamma)*rhofac^(-A-1)*(2*r/raniso^2)) $
          $
          + (-gamma)*r^(-gamma-1)*rhofac^(-A)*(2*r/raniso^2) $
          + r^(-gamma)*(-A)*rhofac^(-A-1)*alpha*r^(alpha-1)*(2*r/raniso^2) $
          + r^(-gamma)*rhofac^(-A)*2/raniso^2

   deriv2 = rhonorm/dpsi1 * (-1*dpsi1^(-2)*dpsi2 * B + 1/dpsi1 * dBdr)
;   print,'Polyfitting second derivative.'
;   if keyword_set(skipconfirm) then begin
;      polyfit_deriv,psi,deriv2,gamma,rhonorm,/d2,/skipconfirm
;   endif else polyfit_deriv,psi,deriv2,gamma,rhonorm,/d2
   deriv2 = smooth(deriv2,10,/nan,/edge_truncate)

   check_deriv2 = num_derivs(psi,deriv1)

endelse

print,'Done.'
print,''

if keyword_set(plot) then begin
   window,xsi=1500,ysi=500,xpos=100
   !p.multi=[0,3,1]
   plot,psi,rhoQ,psym=4,title='rhoQ of psi',xtitle='psi',ytitle='rhoQ',charsize=3,$
        /ylog,/xlog
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x
   

   plot,psi,deriv1,psym=4,title='drho_dpsi',xtitle='psi',ytitle='deriv1',charsize=3,$
        /ylog,/xlog,yra=[1.d-10,1.d4]
   oplot,psi,check_deriv1,color='0000FF'x,thick=3
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x

   plot,psi,deriv2,psym=4,title='d2rho_dpsi2',xtitle='psi',ytitle='deriv2',charsize=3,$
        /ylog,/xlog,yra=[1.d-10,1.d4]
   oplot,psi,check_deriv2,color='0000FF'x,thick=3
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x

   !p.multi=[0,1,1]
   wait,3
endif

openw,4,'derivs.dat'
printf,4,'gamma=',gamma
for i=0,n_elements(psi)-1 do begin
   printf,4,r[i],rhoQ[i],psi[i],deriv1[i],deriv2[i]
endfor
close,4


stop
end

