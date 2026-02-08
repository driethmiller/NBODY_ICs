pro kaz_derivs,r,alpha,beta,gamma,rho,mofr,deriv2,plot=plot

  for i=0L,n_elements(rho)-1 do begin
     if not finite(rho[i]) then begin
        print,'Found NAN in rho.'
        stop
     endif else if not finite(mofr[i]) then begin
        print,'Found NAN in mofr.'
        stop
     endif
  endfor

  rs = 1
  G = 1

  drho_dr = 1.d0 * rho * (-(gamma/r) -((beta-gamma)/rs)*(((r/rs)^(alpha-1))/(1+((r/rs)^(alpha)))))

  comp_drho_dr = dydx(r,rho)
  
  d2rho_dr2= 1.d0 * (((drho_dr/rho)^2)  + gamma/r^2 - ((beta-gamma)/(rs^2))* (r/rs)^(alpha-1) *$
              ((((alpha-1)/(r/rs) * (1+(r/rs)^(alpha)))-alpha*(r/rs)^(alpha-1))/$
               ((1+((r/rs)^alpha))^2)))* rho
  
  comp_d2rho_dr2 = dydx(r,drho_dr)

  wh = where(finite(d2rho_dr2) eq 0,nwh)
  if nwh gt 0 then d2rho_dr2[wh] = comp_d2rho_dr2[wh]
  d2rho_dr2 = smooth(d2rho_dr2,10,/nan,/edge_truncate)

  d2rho_dphi2= 1.d0 * (r^2 /(G*mofr)^2) * (d2rho_dr2 * r^2  + $
                                   (drho_dr *(( 2 *r * mofr - 4*!dpi*r^4*rho)$
                                              / mofr)))

  
  deriv2 = d2rho_dphi2
  
;  wh = where(finite(deriv2) eq 0,nwh)
;  if (nwh gt 0) then deriv2[wh] = 0.d0

  if keyword_set(plot) then begin
     window,xsi=1500,ysi=500
     !p.multi=[0,3,1]
     plot,r,drho_dr,psym=4,title='drho_dr',xtitle='r',charsize=3,/xlog,yra=[min(drho_dr),1.d2],ystyle=1
     oplot,r,comp_drho_dr,color='0000FF'x,thick=3
     plot,r,d2rho_dr2,psym=4,title='d2rho_dr2',xtitle='r',charsize=3,/xlog,/ylog,$
          yra=[1.d-40,1.d40],ystyle=1
     oplot,r,comp_d2rho_dr2,color='0000FF'x,thick=3
     plot,r,d2rho_dphi2,psym=4,title='d2rho_dphi2',xtitle='r',charsize=3,/xlog,/ylog,$
          yra=[1.d-40,1.d40],ystyle=1
     !p.multi=[0,1,1]
     wait,3
  endif

  print,'DRHO_DR:'
  is_mono,drho_dr
  print,''
  print,'D2RHO_DR2:'
  is_mono,d2rho_dr2
  print,''
  print,'D2RHO_DPHI2:'
  is_mono,deriv2

  openw,1,'kaz_derivs.dat'
  for i=0L,n_elements(r)-1 do begin
     printf,1,format='(e21.13,e21.13,e21.13,e21.13)',r[i],drho_dr[i],d2rho_dr2[i],deriv2[i]
  endfor
  close,1

;stop
end



