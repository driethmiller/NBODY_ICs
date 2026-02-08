pro make_snap_ICs,test=test,gas=gas,nbody=nbody,snap1=snap1,snap2=snap2,zerou=zerou

  if not keyword_set(snap1) and not keyword_set(snap2) then begin
     snapchoice=0
     while snapchoice eq 0 do begin
        print,'Enter 1 for snap1 or 2 for snap2 Gadget format:'
        read,snapchoice
        if snapchoice eq 1 then snap1=1
        if snapchoice eq 2 then snap2=1
        if snapchoice ne 1 and snapchoice ne 2 then snapchoice=0
     endwhile
  endif else begin
     if keyword_set(snap1) then snapchoice=1
     if keyword_set(snap2) then snapchoice=2
  endelse

  if not keyword_set(gas) and not keyword_set(nbody) then begin
     partchoice=10
     while partchoice eq 10 do begin
        print,'Enter 0 for gas ICs or 1 for nbody ICs:'
        read,partchoice
        if partchoice eq 1 then part=0
        if partchoice eq 2 then part=1
        if partchoice ne 0 and snapchoice ne 1 then snapchoice=10
     endwhile
  endif else begin
     if keyword_set(gas) then partchoice=0
     if keyword_set(nbody) then partchoice=1
  endelse

  if partchoice eq 0 then begin
     readcol,'gas.dat',skip=1,$
             x,y,z,vx,vy,vz,datmass,u,rho,h,datpot,ax,ay,az
  endif else if partchoice eq 1 then begin
     readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,datmass,datpot,skip=2
  endif else begin
     print,'You have not chosen a particle type; cannot continue.'
     stop
  endelse

  outname = 'Gadget_ICs_snap'+strcompress(snapchoice,/remove_all)+'.gad.'+$
            strcompress(partchoice,/remove_all)

  npart = long(n_elements(x))

  if partchoice eq 0 then begin
     n0 = npart
     n1 = 0L
  endif else if partchoice eq 1 then begin
     n0 = 0L
     n1 = npart
  endif

  bytesleft = 256 - 6*4 - 6*8 - 8 - 8 - 4 - 4 -6*4 - 4 - 4 - 8 - 8 - 8 - 8 $
              - 4 - 4 - 6*4 - 4 - 4

  blksize = long(0)

  openw,1,outname,/f77_unformatted,/swap_if_big_endian

;;  header = create_struct('Npart',[0L,npart,0L,0L,0L,0L],$
;                         'Massarr',[0.d0,0.d0,0.d0,0.d0,0.d0,0.d0],$
;                         'Time',0.d0,$
;                         'Redshift',0.d0,$
;                         'FlagSfr',0L,$
;                         'FlagFeedback',0L,$
;                         'Nall',[0L,npart,0L,0L,0L,0L],$
;                         'FlagCooling',0L,$
;                         'NumFiles',1L,$
;                         'BoxSize',0.d0,$
;                         'Omega0',0.d0,$
;                         'OmegaLambda',0.d0,$
;                         'HubbleParam',0.d0,$
;                         'FlagAge',0L,$
;                         'FlagMetals',0L,$
;                         'NallHW',[0L,0L,0L,0L,0L,0L],$
;                         'flag_entr_ics',0L,$
;                         'iter',100L,$
;                         'fill',bytarr(bytesleft))

  header = create_struct('npart0',n0,$
                         'npart1',n1,$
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
                         'npartTotal0',0L,$
                         'npartTotal1',npart,$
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
  if keyword_set(snap2) then writeu,1,headID
  writeu,1,header

  pos = fltarr(3,npart)
  vel=fltarr(3,npart)
  acce=fltarr(3,npart)
  id=lindgen(npart)
  mass=fltarr(npart)
  pot=fltarr(npart)
  
  for i=0L,npart-1 do begin
     pos[0,i] = x[i]
     pos[1,i] = y[i]
     pos[2,i] = z[i]
     vel[0,i] = vx[i]
     vel[1,i] = vy[i]
     vel[2,i] = vz[i]
     acce[i] = [0.,0.,0.]
     mass[i] = datmass[i]
     pot[i] = datpot[i]
  endfor

  posID = 'POS '
  if keyword_set(snap2) then writeu,1,posID
  writeu,1,pos

  velID = 'VEL '
  if keyword_set(snap2) then writeu,1,velID
  writeu,1,vel

  idID = 'ID  '
  if keyword_set(snap2) then writeu,1,idID
  writeu,1,id

  massID = 'MASS'
  if keyword_set(snap2) then writeu,1,massID
  writeu,1,mass
  
  uID = 'U   '
  if partchoice eq 0 then begin
     if keyword_set(snap2) then writeu,1,uID
     if keyword_set(zerou) then u = replicate(1.e4,n_elements(u))
     writeu,1,u
  endif

  densID = 'RHO '
  if partchoice eq 0 then begin
     if keyword_set(snap2) then writeu,1,densID
     writeu,1,rho
  endif
  
  hID = 'HSML'
  if partchoice eq 0 then begin
     if keyword_set(snap2) then writeu,1,hID
     writeu,1,h
  endif

  potID = 'POT '
  if keyword_set(snap2) then writeu,1,potID
  writeu,1,pot

  acceID = 'ACCE'
  if keyword_set(snap2) then writeu,1,acceID
  writeu,1,acce

  close,1


  if keyword_set(test) then begin
     read_gadget,outname,s0,s1,s2,s3,s4,s5,tpos,iter,snap2=snap2,/verbose
     !p.multi=[0,2,1]
     plot,s1.x,s1.y,psym=3,title='x vs y'
     oplot,x,y,psym=3,color='0000FF'x
     plot,s1.vx,s1.vy,psym=3,title='vx vs vy'
     oplot,vx,vy,psym=3,color='0000FF'x
     !p.multi=[0,1,1]
     print,'Total mass = ',total(s1.mass)
     print,'Total potential = ',total(s1.pot)
     T =  total(0.5 * s1.mass * (s1.vx^2 + s1.vy^2 + s1.vz^2))
     W = 0.5*total(s1.mass * s1.pot)
     print,'2T/W = ',2*T/abs(W)
  endif

end
