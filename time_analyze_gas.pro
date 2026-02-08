pro time_analyze_gas,prefix,stepsize,logbin=logbin

  maxit=0L
  print,"Enter max iteration number:"
  read,maxit

  window,xsi=700,ysi=600,xpos=2000,ypos=100
  
  counter=0
  !p.multi=[0,1,2]

  if (maxit lt 10) then begin
     fullfile = strcompress(prefix+'00'+string(maxit),/remove_all)
  endif else if (maxit lt 100) then begin
     fullfile = strcompress(prefix+'0'+string(maxit),/remove_all)
  endif else fullfile = strcompress(prefix+string(maxit),/remove_all)

  read_gadget,prefix+'000',s0,s1,s2,s3,s4,s5,/snap2
  read_gadget,fullfile,f0,f1,f2,f3,f4,f5,tpos,iter,/snap2

  getr,s0,rs
  getr,f0,rf

  plot,rs,s0.rho,psym=4,title='Density Evolution',xtitle='r',ytitle='Density',charsize=1.5
  oplot,rf,f0.rho,psym=4,color='0000FF'x
  XYOutS,0.6,0.9,/normal,'White: Time 0',charsize=1.5
  XYOutS,0.6,0.87,/normal,'Red: Time '+strcompress(tpos,/remove_all),charsize=1.5,$
         color='0000FF'x

  plot,rs,s0.u,psym=4,title='Internal Energy Evolution',xtitle='r',ytitle='u',charsize=1.5
  oplot,rf,f0.u,psym=4,color='0000FF'x
  XYOutS,0.6,0.4,/normal,'White: Time 0',charsize=1.5
  XYOutS,0.6,0.37,/normal,'Red: Time '+strcompress(tpos,/remove_all),charsize=1.5,$
         color='0000FF'x


  !p.multi=[0,1,1]


end
     
