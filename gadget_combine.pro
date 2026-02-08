pro gadget_combine,gasfile,halofile,$
                   readsnap2=readsnap2,$
                   writesnap2=writesnap2,$
                   plot=plot,test=test

  read_gadget,gasfile,g0,g1,g2,g3,g4,g5,tpos,iter,snap2=readsnap2
  read_gadget,halofile,h0,h1,h2,h3,h4,h5,tpos,iter,snap2=readsnap2

  Ngas = long(n_elements(g0.x))
  Nhalo = long(n_elements(h1.x))
  Ntotal = Ngas + Nhalo

  pos = fltarr(3,Ntotal)
  vel = fltarr(3,Ntotal)
  acce = fltarr(3,Ntotal)
  id = lindgen(Ntotal)
  mass = fltarr(Ntotal)
  pot = fltarr(Ntotal)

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

  if keyword_set(test) then begin
     white='FFFFFF'x
     black='000000'x
     red='0000FF'x
     pink='FFCCFF'x
     gold='0FC0FC'x
     yellow='00FFFF'x
     mint='CCFFCC'x
     green='00FF00'x
     bluegreen='C0FC0F'x
     cyan='FFFF00'x
     superblue='F0CF0C'x
     blue='FF0000'x
     indigo='FF9999'x
     lavender='FFCCCC'x
     magenta='CC00CC'x
     purple='FF00FF'x
     
     win,800
     plot,h1.x,h1.y,psym=3,/nodata
     oplot,h1.x,h1.y,psym=3,color=cyan
     oplot,g0.x,g0.y,psym=3,color=red
     stop

     oplot,x[0:Ngas-1],y[0:Ngas-1],psym=3,color=indigo
     stop

     oplot,x[Ngas:Ntotal-1],y[Ngas:Ntotal-1],psym=3,color=green
     stop

  endif


  bytesleft = 256 - 6*4 - 6*8 - 8 - 8 - 4 - 4 -6*4 - 4 - 4 - 8 - 8 - 8 - 8 $
              - 4 - 4 - 6*4 - 4 - 4
  
  blksize = long(0)

  f77=1
  if keyword_set(writesnap2) then f77=0
  openw,1,'Gadget_ICs.gad',f77_unformatted=f77,/swap_if_big_endian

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
                         'num_files',1L,$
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
  
  headID = 'HEAD'
  if keyword_set(writesnap2) then begin
     writeu,1,long(4)
     writeu,1,headID
     writeu,1,long(4)
     writeu,1,long(4)
     writeu,1,long(256)
     writeu,1,header
     writeu,1,long(256)
  endif else writeu,1,header
  
  posID = 'POS '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,posID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4*3)
     writeu,1,pos
     writeu,1,long(Ntotal*4*3)
  endif else writeu,1,pos
  
  velID = 'VEL '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,velID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4*3)
     writeu,1,vel
     writeu,1,long(Ntotal*4*3)
  endif else writeu,1,vel

  idID = 'ID  '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,idID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4)
     writeu,1,id
     writeu,1,long(Ntotal*4)
  endif else writeu,1,id

  massID = 'MASS'
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,massID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4)
     writeu,1,mass
     writeu,1,long(Ntotal*4)
  endif else writeu,1,mass

  ;; ***************************************************
  ;; Only the gas particles have this
  uID = 'U   '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,uID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ngas*4)
     writeu,1,g0.u
     writeu,1,long(Ngas*4)
  endif else writeu,1,g0.u
  
  densID = 'RHO '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,densID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ngas*4)
     writeu,1,g0.rho
     writeu,1,long(Ngas*4)
  endif else writeu,1,g0.rho

  hID = 'HSML'
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,hID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ngas*4)
     writeu,1,g0.h
     writeu,1,long(Ngas*4)
  endif else writeu,1,g0.h
  ;; **************************************************
  
  potID = 'POT '
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,potID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4)
     writeu,1,pot
     writeu,1,long(Ntotal*4)
  endif else writeu,1,pot

  acceID = 'ACCE'
  if keyword_set(writesnap2) then begin
     writeu,1,4L
     writeu,1,acceID
     writeu,1,4L
     writeu,1,4L
     writeu,1,long(Ntotal*4)
     writeu,1,acce
     writeu,1,long(Ntotal*4)
  endif else writeu,1,acce

  close,1

  if keyword_set(plot) then begin
     read_gadget,'Gadget_ICs.gad',s0,s1,s2,s3,s4,s5,tpos,iter,snap2=writesnap2,/verbose
     win,800
     plot,s1.x,s1.y,/nodata,xtitle='x',ytitle='y',title='Composite Plot',charsize=1.5

     white='FFFFFF'x
     black='000000'x
     red='0000FF'x
     pink='FFCCFF'x
     gold='0FC0FC'x
     yellow='00FFFF'x
     mint='CCFFCC'x
     green='00FF00'x
     bluegreen='C0FC0F'x
     cyan='FFFF00'x
     superblue='F0CF0C'x
     blue='FF0000'x
     indigo='FF9999'x
     lavender='FFCCCC'x
     magenta='CC00CC'x
     purple='FF00FF'x
     
      oplot,s1.x,s1.y,psym=3,color=cyan
      oplot,s0.x,s0.y,psym=3,color=red

      XYOutS,0.8,0.2,/normal,'Gas Particles',color=red,charsize=1.5
      XYOutS,0.8,0.17,/normal,'DM Particles',color=cyan,charsize=1.5
   endif

end
