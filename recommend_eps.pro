pro recommend_eps,file,gadget=gadget,snap1=snap1
  
  if keyword_set(gadget) then begin
     if keyword_set(snap1) then begin
        read_gadget,file,s0,s1,s2,s3,s4,s5,tpos,iter
     endif else read_gadget,file,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2
     getr,s1,r
  endif else begin
     if n_elements(file) eq 0 then file='nbody.dat'
     openr,1,file
     readf,1,npart,tpos,iter,G
     npart = long(npart)
     iter = long(iter)
     readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
     close,1
     readcol,file,format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot
     r = sqrt(x^2+y^2+z^2)
  endelse
  
  wh001 = where(r lt 0.01,nwh001)
  wh01 = where(r lt 0.1,nwh01)
  wh1 = where(r lt 1.,nwh1)
  wh5 = where(r lt 5.,nwh5)
  wh10 = where(r lt 10., nwh10)
  wh20 = where(r lt 20., nwh20)
  if not keyword_set(gadget) then whrvir = where(r gt rvir, nwhrvir)

  V001 = 4./3. * !dpi * 0.01^3
  V01 = 4./3. * !dpi * 0.1^3
  V1 = 4./3. * !dpi * 1.^3
  V5 = 4./3. * !dpi * 5.^3
  V10 = 4./3. * !dpi * 10.^3
  V20 = 4./3. * !dpi * 20.^3
  
  N001 = (nwh001/V001)^(-0.33333)
  N01 = (nwh01/V01)^(-0.33333)
  N1 = (nwh1/V1)^(-0.33333)
  N5 = (nwh5/V5)^(-0.33333)
  N10 = (nwh10/V10)^(-0.33333)
  N20 = (nwh20/V20)^(-0.33333)

  print,''
  print,'Number of particles found within radius:'
  print,''
  print,'r = 0.01 :',nwh001
  print,'r = 0.1 :',nwh01
  print,'r = 1.0 :',nwh1
  print,'r = 5.0 :',nwh5
  print,'r = 10.0 :',nwh10
  print,'r = 20.0 :',nwh20

  print,''
  print,'Average Particle Spacing at radius:'
  print,''
  print,'r = 0.01 :',N001
  print,'r = 0.1 :',N01
  print,'r = 1.0 :',N1
  print,'r = 5.0 :',N5
  print,'r = 10.0 :',N10
  print,'r = 20.0 :',N20
  print,''
  
  if not keyword_set(gadget) then begin
     print,'Particles outside virial radius: ',nwhrvir
     print,''
  endif

end
