@invertfunction

pro plot_tdyn,filename,nbins,gadget=gadget,snap2=snap2,ylog=ylog,xlog=xlog,useall=useall

  if keyword_set(gadget) then begin
     read_gadget,filename,s,s1,s2,s3,s4,s5,nobj,iter,tpos
  endif else begin
     readsdf,filename,s,nobj,/nbody
  endelse
  getr,s,r

  ;openr,1,'nbody.dat'
  ;readf,1,format='(i,f,i,f)',npart,tpos,iter,G
  ;close,1

  G =  1.d0

  if keyword_set(useall) then begin
     tdyn = sqrt(3*!dpi / ( 16. * G * s.rho))
     plot,r,tdyn,psym=-4,title='Dynamical Time',ytitle='t(r)',xtitle='r',$
          charsize=1.5,ylog=ylog,xlog=xlog
     equation = 't_dyn(r) = sqrt( (3 pi) / (16 G rho(r)))'
     XYOutS,.2,.8,/normal,equation,charsize=1.5
     XYOutS,.2,.77,/normal,'G = '+strcompress(G,/remove_all),charsize=1.5
  endif else begin
     mass = s.mass
     sortr = sort(r)
     r = r[sortr]
     mass = mass[sortr]
     
     
     if (n_elements(nbins) eq 0) then nbins=30
     nperbin = n_elements(r)/nbins
     aver = dblarr(nbins)
     averho = dblarr(nbins)
     tdyn = dblarr(nbins)
     FOR k=0L,nbins-1 DO BEGIN
        index=indgen(nperbin) + k*nperbin
        aver[k]=mean(r[index])
        rmax = max(r[index])
        rmin = min(r[index])
        averho[k] = total(mass[index]) / (1.3333 * !pi * (rmax^3 - rmin^3))
        tdyn[k] = sqrt(3*!dpi/(16.*G*averho[k]))
        print,'Dynamical time at r = '+strcompress(aver[k],/remove_all)+':',tdyn[k]
     ENDFOR
     
     plot,aver,tdyn,psym=-4,title='Dynamical Time',ytitle='t(r)',xtitle='r',charsize=1.5,ylog=log,xlog=log
     equation = 't_dyn(r) = sqrt( (3 pi) / (16 G rho(r)))'
     XYOutS,.2,.8,/normal,equation,charsize=1.5
     XYOutS,.2,.77,/normal,'G = '+strcompress(G,/remove_all),charsize=1.5
  endelse

end



  
