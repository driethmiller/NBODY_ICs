pro test_gadget_write,gasfile,halofile,skiphead=skiphead,skip3d=skip3d

  read_gadget,gasfile,g0,g1,g2,g3,g4,g5
  read_gadget,halofile,h0,h1,h2,h3,h4,h5

  Ngas = long(n_elements(g0.x))
  Nhalo = long(n_elements(h1.x))
  Ntotal = Ngas + Nhalo

  bytesleft = 256 - 6*4 - 6*8 - 8 - 8 - 4 - 4 - 6*4 - 4 - 4 - 8 - 8 - 8 - 8 $
              - 4 - 4 - 6*4 - 4 - 4
 
  openw,1,'Gadget_ICs.gad'

  header = create_struct('npart0',Ngas,$
                         'npart1',Nhalo,$
                         'npart2',0L,$
                         'npart3',0L,$
                         'npart4',0L,$
                         'npart5',0L,$
                         'mass0',0.d0,$
                         'mass1',0.d0,$
                         'mass2',0.d0,$
                         'mass3',0.d0,$
                         'mass4',0.d0,$
                         'mass5',0.d0,$
                         'time',0.d0,$
                         'redshift',0.d0,$
                         'flag_sfr',0L,$
                         'flag_feedback',0L,$
                         'npartTotal0',Ngas,$
                         'npartTotal1',Nhalo,$
                         'npartTotal2',0L,$
                         'npartTotal3',0L,$
                         'npartTotal4',0L,$
                         'npartTotal5',0L,$
                         'flag_cooling',0L,$
                         'num_files',0L,$
                         'BoxSize',0.d0,$
                         'Omega0',0.d0,$
                         'OmegaLambda',0.d0,$
                         'HubbleParam',0.d0,$
                         'flag_stellarage',0L,$
                         'flag_metals',0L,$
                         'npartTotalHighWord0',0L,$
                         'npartTotalHighWord1',0L,$
                         'npartTotalHighWord2',0L,$
                         'npartTotalHighWord3',0L,$
                         'npartTotalHighWord4',0L,$
                         'npartTotalHighWord5',0L,$
                         'flag_entropy_instead_u',0L,$
                         'iter',0L,$
                         'fill',bytarr(bytesleft))

  sizeofint = 4L
  sizeofchar = 1L
  sizeoffloat = 4L
  sizeofheader = 256L


  if not keyword_set(skiphead) then begin
     headID = 'HEAD'
     writeu,1,(sizeofint + 4*sizeofchar)
     writeu,1,headID
     writeu,1,(sizeofheader + 2*sizeofint)
     writeu,1,(sizeofint + 4*sizeofchar)
     
     writeu,1,sizeofheader
     writeu,1,header
     writeu,1,sizeofheader
  endif

  pos = fltarr(3,Ntotal)
  vel = fltarr(3,Ntotal)
  acce = fltarr(3,Ntotal)
  id = lindgen(Ntotal)
  mass = fltarr(Ntotal)
  pot = fltarr(Ntotal)
  u = g0.u
  h = g0.h
  rho = g0.rho

  x = [g0.x,h1.x]
  y = [g0.y,h1.y]
  z = [g0.z,h1.z]
  vx = [g0.vx,h1.vx]
  vy = [g0.vy,h1.vy]
  vz = [g0.vz,h1.vz]
  mass = [g0.mass,h1.mass]
  pot = [g0.pot,h1.pot]

  for i=0L,Ntotal-1 do begin
     pos[0,i] = x[i]
     pos[1,i] = y[i]
     pos[2,i] = z[i]
     vel[0,i] = vx[i]
     vel[1,i] = vy[i]
     vel[2,i] = vz[i]
     acce[i] = [0.,0.,0.]
     mass[i] = mass[i]
     pot[i] = pot[i]
  endfor

  if not keyword_set(skip3d) then begin
     posID = 'POS '
     writeu,1,(sizeofint + 4*sizeofchar)
     writeu,1,posID
     writeu,1,(Ntotal * 3 * sizeoffloat + 2*sizeofint)
     writeu,1,(sizeofint + 4*sizeofchar)
     
     writeu,1,Ntotal * 3 * sizeoffloat
     writeu,1,pos
     writeu,1,Ntotal * 3 * sizeoffloat
     
     velID = 'VEL '
     writeu,1,(sizeofint + 4*sizeofchar)
     writeu,1,velID
     writeu,1,(Ntotal * 3 * sizeoffloat + 2*sizeofint)
     writeu,1,(sizeofint + 4*sizeofchar)
     
     writeu,1,Ntotal * 3 * sizeoffloat
     writeu,1,vel
     writeu,1,Ntotal * 3 * sizeoffloat
  endif

;  idID = 'ID  '
;  writeu,1,(sizeofint + 4*sizeofchar)
;  writeu,1,idID
;  writeu,1,(Ntotal * sizeofint + 2*sizeofint)
;  writeu,1,(sizeofint + 4*sizeofchar)

;  writeu,1,Ntotal * sizeofint
;  writeu,1,id
;  writeu,1,Ntotal * sizeofint

;  massID = 'MASS'
;  writeu,1,(sizeofint + 4*sizeofchar)
;  writeu,1,massID
;  writeu,1,(Ntotal * sizeoffloat + 2*sizeofint)
;  writeu,1,(sizeofint + 4*sizeofchar)

;  writeu,1,Ntotal * sizeoffloat
;  writeu,1,mass
;  writeu,1,Ntotal * sizeoffloat

;  if (Ngas gt 0) then begin
;     uID = 'U   '
;     writeu,1,(sizeofint + 4*sizeofchar)
;     writeu,1,uID
;     writeu,1,(Ngas * sizeoffloat + 2*sizeofint)
;     writeu,1,(sizeofint + 4*sizeofchar)
     
;     writeu,1,Ngas * sizeoffloat
;     writeu,1,id
;     writeu,1,Ngas * sizeoffloat
     
;     densID = 'RHO '
;     writeu,1,(sizeofint + 4*sizeofchar)
;     writeu,1,densID
;     writeu,1,(Ngas * sizeoffloat + 2*sizeofint)
;     writeu,1,(sizeofint + 4*sizeofchar)

;     writeu,1,Ngas * sizeoffloat
;     writeu,1,rho
;     writeu,1,Ngas * sizeoffloat

;     hID = 'HSML'
;     writeu,1,(sizeofint + 4*sizeofchar)
;     writeu,1,hID
;     writeu,1,(Ngas * sizeoffloat + 2*sizeofint)
;     writeu,1,(sizeofint + 4*sizeofchar)

 ;    writeu,1,Ngas * sizeoffloat
 ;    writeu,1,h
 ;    writeu,1,Ngas * sizeoffloat


  ;endif
  
  for i=0,10L-1  do print,pos[*,i]

  close,1


  print,header
end
