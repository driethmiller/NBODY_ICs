@num_derivs
@invertfunction

function get_integral,r,eps,rvir,rd,Mrvir,AA

  n = n_elements(r)
  integral = dblarr(n)
  dr = shift(r,-1) - r
  dr[n-1] = dr[n-2]

  integral[0] = Mrvir / (4*!dpi*AA/rvir^eps) 

  for i=1L,n-1 do begin
     integral[i] = integral[i-1] + $
                   (r[i-1]^(2+eps) * exp(-r[i-1]/rd) + r[i]^(2+eps) * exp(-r[i]/rd)) / 2.d0 * dr[i]
  endfor

  return,integral
end


pro gen_derivs,r,rhonorm,raniso,rhoQ,psi,mofr,alpha,beta,gamma,rvir,rdecay,d1,d2,$
               plot=plot,fix=fix

  ; ***************************************************************
  ; This block is for read-in testing.  Commented out during actual use.
  ;print,'reading derivs.dat'
  ;readcol,'derivs.dat',r,rhoQ,psi,d1,d2
  ;print,'reading massprofile.dat'
  ;readcol,'massprofile.dat',rmass,mofr
  ;print,'reading densprofile.dat'
  ;openr,1,'densprofile.dat'
  ;readf,1,alpha,beta,gamma,rhonorm,rvir,rdecay
  ;close,1
  ; ***************************************************************

  ra = raniso
  rs = 1.d0 ; scale radius...usually 1.
  c = rvir / rs
  G = 1.d0
  rd = rdecay
  eps=(-gamma-beta*c^alpha)/(1.d0+c^alpha)+(rvir/rd)
  AA = rhonorm / (c^gamma * (1+c^alpha)^((beta-gamma)/alpha)) * exp(rvir/rd)

  invertfunction_old,mofr,r,rvir,Mrvir
  invertfunction_old,psi,r,rvir,psi_rvir

  ;; Compute the first deriative drhoQ_dpsi WITHOUT an exponential
  ;; tail.

  rhofac = double(1+r^(alpha))
  anisofac = double(1 + r^2/raniso^2)
  rho = double(rhoQ / anisofac)

  dpsi1 = -mofr/r^2
  dpsi2 = -(4*!dpi*rho - 2*mofr/r^3.)
  
  A = ((beta-gamma)/alpha)
  
  B = -gamma * r^(-1-gamma) * rhofac^(-A) * anisofac $
      +r^(-gamma)*(-A)*rhofac^(-1-A)*alpha*r^(alpha-1)*anisofac $
      +r^(-gamma)*rhofac^(-A)*(2*r/raniso^2)
  
  d1 = rhonorm/dpsi1 * B  ;; This is the first derivative without exp tail.

  ;; Now we check to see if an exponential tail exists on the density
  ;; profile, and if necessary adjust the derivatives.

  if exp(rvir/rd) gt 1.00000001d0 then begin
     print,'exp(rvir/rd) = ',exp(rvir/rd)
     print,'Calculating effects of exponential tail on first derivative.'

     wh = where(r ge rvir)
     rr = r[wh]
     
     gint = get_integral(rr,eps,rvir,rd,Mrvir,AA)
     
     denom = 4*!dpi*G * gint
     dphi_dr = 4 * !dpi * G * AA * rs / (rvir^eps * rr^2) * gint
     
     numer = rr^(2.+eps) * exp(-rr/rd) * ( (eps/rr - 1./rd)*(1.+rr^2./ra^2.) + 2.*rr/ra^2. )
     
     expo_d1 = - numer / denom
     
     test_d1 = d1
     test_d1[wh] = expo_d1
     
     ;; ****************************************************************************
     ;; This block forces a monotonicity in the first derivative, but
     ;; leaves a kink in the curve.
     if keyword_set(fix) then begin
        counter=0
        for i=0L,n_elements(psi)-1 do begin
           if test_d1[i] gt d1[i] then counter++
        endfor
        
        changes = intarr(counter)
        j = 0L
        
        for i=0L,n_elements(psi)-1 do begin
           if test_d1[i] gt d1[i] then begin
              test_d1[i] = d1[i]
              changes[j++] = i
           endif
        endfor
        
        changes -= n_elements(changes)/2
        test_d1[changes] = smooth(test_d1[changes],30,/nan,/edge_truncate)
     endif
     ;; *****************************************************************************
     
     
     analytic_d1 = smooth(test_d1,20,/nan,/edge_truncate)
     
  endif else analytic_d1 = d1


  ;; Now calculate the second derivative without exponential tail.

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
  
  d2 = rhonorm/dpsi1 * (-1*dpsi1^(-2)*dpsi2 * B + 1/dpsi1 * dBdr)
  
  if exp(rvir/rd) gt 1.00000001d0 then begin

     print,'Calculating effects of exponentail tail on second derivative.'

     numer_d2 = expo_d1 * ( (2+eps)/rr - 1./rd + (-eps*rr^(-2) * (1+rr^2/ra^2) + $
                                                  (eps/rr-1./rd)*2.*rr/ra^2 + 2./ra^2) / $
                            ( (eps/rr-1./rd)*(1.+rr^2/ra^2) + 2.*rr/ra^2) $
                            - (gint)^(-1.) * $
                            (rr^(2+eps) * exp(-rr/rd) - rvir^(2+eps) * exp(-rvir/rd)))
     
     denom_d2 = - 4 * !dpi * G * AA * rs / (rvir^eps * rr^2) * gint
     expo_d2 = numer_d2 / denom_d2
     
     test_d2 = d2
     test_d2[wh] = expo_d2
     
     analytic_d2 = test_d2
     
  endif else analytic_d2 = d2

  num_d1 = smooth(num_derivs(psi,rhoQ),20,/nan,/edge_truncate)
  num_d2 = smooth(num_derivs(psi,num_d1),20,/nan,/edge_truncate)

  num_analytic_d2 = smooth(num_derivs(psi,analytic_d1),20,/nan,/edge_truncate)


  if keyword_set(plot) then begin
   window,xsi=1500,ysi=500,xpos=1500
   !p.multi=[0,3,1]
   plot,psi,rhoQ,psym=4,title='rhoQ of psi',xtitle='psi',ytitle='rhoQ',charsize=3,$
        /ylog,/xlog
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x


   plot,psi,analytic_d1,psym=4,title='drho_dpsi',xtitle='psi',ytitle='deriv1',charsize=3,$
        /ylog,/xlog,yra=[1.d-10,1.d4]
   oplot,psi,num_d1,color='0000FF'x,thick=2
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x


   plot,psi,analytic_d2,psym=4,title='d2rho_dpsi2',xtitle='psi',ytitle='deriv2',charsize=3,$
        /ylog,/xlog,yra=[1.d-10,1.d4]
   oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x
   oplot,psi,num_d2,color='0000FF'x,thick=2
   oplot,psi,num_analytic_d2,color='F0CF0C'x,thick=2
   !p.multi=[0,1,1]
endif

  print,''
  print,'Which derivative to use?'
  print,'0: analytic (white)'
  print,'1: numeric (red)'
  print,'2: numeric second derivative of analytic first derivative (blue)'
  read,which_deriv
  print,''

  case which_deriv of
     0: d2 = analytic_d2
     1: d2 = num_d2
     2: d2 = num_analytic_d2
     else: d2 = num_analytic_d2
  endcase 


end


