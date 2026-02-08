pro TW,prefix,stepsize,do_dat=do_dat,list=list

  print,"Enter max time step."
  read, maxit

  PE = dblarr(maxit/stepsize+1)
  KE = dblarr(maxit/stepsize+1)
  time = dblarr(maxit/stepsize+1)
  
  counter=0
  for i=0L,maxit,stepsize do begin
     if (i lt 10) then begin
        fullfile = strcompress(prefix+'00'+string(i),/remove_all)
     endif else if (i lt 100) then begin
        fullfile = strcompress(prefix+'0'+string(i),/remove_all)
     endif else fullfile = strcompress(prefix+string(i),/remove_all)
     read_gadget,fullfile,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2
     s = s1
     nobj = n_elements(s)
     
     x = s.x
     y = s.y
     z = s.z
     
     vx = s.vx
     vy = s.vy
     vz = s.vz
     
     KE[counter] = total(0.5 * s.mass * (s.vx^2 + s.vy^2 + s.vz^2))
     PE[counter] = 0.5*total(s.mass * s.pot)
     time[counter] = tpos

     counter++

  endfor

  plot,time,2*KE/abs(PE),psym=-4,title='Virial Energy Conservation',xtitle='time',$
       ytitle='2T/W',charsize=1.5

  if keyword_set(do_dat) then begin
     readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot,skip=2
     KEdat = total(0.5* mass * (vx^2+vy^2+vz^2))
     PEdat = 0.5*total(mass * pot)
     TWdat = replicate(2*KEdat / abs(PEdat),n_elements(time))
     print,TWdat
     oplot,time,TWdat,color='00FF00'x
  endif

  if keyword_set(list) then begin
     for i=0L,n_elements(KE)-1 do print,2*KE[i]/PE[i]
  endif

end
     

  
