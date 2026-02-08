;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; Example of how file format of Gadget can be read-in  ;;
;; in IDL                                               ;;
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
pro read_gadget,filename,s0,s1,s2,s3,s4,s5,time,iter,header,snap2=snap2,$
                verbose=verbose,diag=diag,headonly=headonly,silent=silent

    snap2=1
    fname=filename
    
    npart=lonarr(6)	
    massarr=dblarr(6)
    time=0.0D
    redshift=0.0D
    flag_sfr=0L
    flag_feedback=0L
    npartTotal=lonarr(6)	
    flag_cooling=0L
    num_files=0L
    BoxSize=0.d0
    Omega0=0.d0
    OmegaLambda=0.d0
    HubbleParam=0.d0
    flag_stellarage=0L
    flag_metals=0L
    npartTotalHighWord=lonarr(6)
    flag_entropy_instead_u=0L
    iter=0L
    bytesleft = 256 - 6*4 - 6*8 - 8 - 8 - 4 - 4 -6*4 - 4 - 4 - 8 - 8 - 8 - 8 $
                 - 4 - 4 - 6*4 - 4 - 4
    la=intarr(bytesleft/2)

    blockID = '    '

    openr,1,fname,/f77_unformatted,/swap_if_big_endian

    if keyword_set(snap2) then begin
       header = create_struct('npart0',0L,$
                              'npart1',0L,$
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
                              'npartTotal1',0L,$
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
       
       readu,1,blockID
       readu,1,header
       npart = [header.npart0,header.npart1,header.npart2,header.npart3,header.npart4,header.npart5]
       if keyword_set(headonly) then goto, finish
       if keyword_set(verbose) then begin
          print,blockID
          print,header
       endif
       time = header.time
       iter = header.iter
    endif else begin
       readu,1,npart,massarr,time,redshift,flag_sfr,flag_feedback,npartTotal,$
             flag_cooling,num_files,BoxSize,Omega0,OmegaLambda,HubbleParam,flag_stellarage,$
             flag_metals,npartTotalHighWord,flag_entropy_instead_u,iter,la
       print,npart
       print,iter
    endelse

    if keyword_set(verbose) then begin
       print,npart[0],' gas particles.'
       print,npart[1],' halo particles.'
       print,npart[2],' disk particles.'
       print,npart[3],' bulge particles.'
       print,npart[4],' star partiles.'
       print,npart[5],' boundary particles.'
    endif

    N=total(npart)
    Ngas=total(npart[0]+npart[2])
    pos=fltarr(3,N)
    vel=fltarr(3,N)
    acce=fltarr(3,N)
    pot=fltarr(N)
    tstp=fltarr(N)
    id=lonarr(N)
    if Ngas gt 0 then begin
       rho=fltarr(Ngas)
       u=fltarr(Ngas)
       hsml=fltarr(Ngas)
    endif

    ind=where((npart gt 0) and (massarr eq 0)) 
    if ind(0) ne -1 then begin
       Nwithmass= total(npart(ind))
       mass=fltarr(Nwithmass)
       if not keyword_set(silent) then print,$
          'Found '+strcompress(long(Nwithmass),/remove_all)+' particles with mass.'
    endif else begin	
       Nwithmass= 0
    endelse

    if not keyword_set(snap2) then begin       
       readu,1,pos
       readu,1,vel
       readu,1,id
       
       if Nwithmass gt 0 then begin
          readu,1,mass
       endif
       
       if Ngas gt 0 then begin
          readu,1,u
          readu,1,rho
          readu,1,hsml
      endif

       readu,1,pot

       close,1
    endif else begin
       ON_IOERROR,ers
       while 1 eq 1 do begin
          readu,1,blockID
          if keyword_set(verbose) then print,blockID
          str = 'readu,1,'+blockID
          res = execute(str)
       endwhile
       ers:close,1
    endelse

    sph_struct = {x:float(0.0), $
                  y:float(0.0), $
                  z:float(0.0), $
                  vx:float(0.0), $
                  vy:float(0.0), $
                  vz:float(0.0), $
                  ax:float(0.0), $
                  ay:float(0.0), $
                  az:float(0.0), $
                  mass:float(0.0), $
                  id:ulong(0.), $
                  u:float(0.0), $
                  rho:float(0.0), $
                  h:float(0.0), $
                  pot:float(0.0),$
                  dt:float(0.0),$
                  endt:float(0.0)}
    
    nbody_struct = {x:float(0.0), $
                    y:float(0.0), $
                    z:float(0.0), $
                    vx:float(0.0), $
                    vy:float(0.0), $
                    vz:float(0.0), $
                    ax:float(0.0), $
                    ay:float(0.0), $
                    az:float(0.0), $
                    mass:float(0.0), $
                    id:ulong(0), $
                    pot:float(0.0), $
                    dt:float(0.0)}
    
    if npart[0] gt 0 then begin
       s0 = replicate(sph_struct,npart[0])     ;; gas
       for i=0L,npart[0]-1 do begin
          s0[i].x = pos[0,i]
          s0[i].y = pos[1,i]
          s0[i].z = pos[2,i]
          s0[i].vx = vel[0,i]
          s0[i].vy = vel[1,i]
          s0[i].vz = vel[2,i]
          s0[i].ax = acce[0,i]
          s0[i].ay = acce[1,i]
          s0[i].az = acce[2,i]
          if massarr[0] ne 0 then begin
             s0[i].mass = massarr[0]
          endif else s0[i].mass = mass[i]
          s0[i].id = id[i]
          s0[i].u = u[i]
          s0[i].rho = rho[i]
          s0[i].pot = pot[i]
          s0[i].h = hsml[i]
          ;;s0[i].endt = endt[i]
       endfor
    endif else s0=0


    if npart[1] gt 0 then begin
       s1 = replicate(nbody_struct,npart[1])   ;; halo
       j=0L
       for i=npart[0],total(npart[0:1])-1 do begin
          s1[j].x = pos[0,i]
          s1[j].y = pos[1,i]
          s1[j].z = pos[2,i]
          s1[j].vx = vel[0,i]
          s1[j].vy = vel[1,i]
          s1[j].vz = vel[2,i]
          s1[j].ax = acce[0,i]
          s1[j].ay = acce[1,i]
          s1[j].az = acce[2,i]
          if massarr[1] ne 0 then begin
             s1[j].mass = massarr[1]
          endif else s1[j].mass = mass[i]
          s1[j].id = id[i]
          s1[j].pot = pot[i]
          j++
       endfor
    endif else s1=0

    if npart[2] gt 0 then begin
       s2 = replicate(sph_struct,npart[2])    ;; disk
       j=0L
       for i=total(npart[0:1]),total(npart[0:2])-1 do begin
          s2[j].x = pos[0,i]
          s2[j].y = pos[1,i]
          s2[j].z = pos[2,i]
          s2[j].vx = vel[0,i]
          s2[j].vy = vel[1,i]
          s2[j].vz = vel[2,i]
          s2[j].ax = acce[0,i]
          s2[j].ay = acce[1,i]
          s2[j].az = acce[2,i]
          if massarr[0] ne 0 then begin
             s2[j].mass = massarr[0]
          endif else s2[j].mass = mass[i]
          s2[j].id = id[i]
          s2[j].u = u[i]
          s2[j].rho = rho[i]
          s2[j].pot = pot[i]
          s2[j].h = hsml[i]
          s2[j].endt = endt[i]
          j++
       endfor
    endif else s2=0

    if npart[3] gt 0 then begin
       s3 = replicate(nbody_struct,npart[3])   ;; bulge
       j=0L
       for i=total(npart[0:2]),total(npart[0:3])-1 do begin
          s3[j].x = pos[0,i]
          s3[j].y = pos[1,i]
          s3[j].z = pos[2,i]
          s3[j].vx = vel[0,i]
          s3[j].vy = vel[1,i]
          s3[j].vz = vel[2,i]
          s3[j].ax = acce[0,i]
          s3[j].ay = acce[1,i]
          s3[j].az = acce[2,i]
          if massarr[1] ne 0 then begin
             s3[j].mass = massarr[1]
          endif else s3[j].mass = mass[i]
          s3[j].id = id[i]
          s3[j].pot = pot[i]
          j++
       endfor
    endif else s3=0

    if npart[4] gt 0 then begin
       s4 = replicate(nbody_struct,npart[4])   ;; stars
       j=0L
       for i=total(npart[0:3]),total(npart[0:4])-1 do begin
          s4[j].x = pos[0,i]
          s4[j].y = pos[1,i]
          s4[j].z = pos[2,i]
          s4[j].vx = vel[0,i]
          s4[j].vy = vel[1,i]
          s4[j].vz = vel[2,i]
          s4[j].ax = acce[0,i]
          s4[j].ay = acce[1,i]
          s4[j].az = acce[2,i]
          if massarr[1] ne 0 then begin
             s4[j].mass = massarr[1]
          endif else s4[j].mass = mass[i]
          s4[j].id = id[i]
          s4[j].pot = pot[i]
          j++
       endfor
    endif else s4=0
    
    if npart[5] gt 0 then begin
       s5 = replicate(nbody_struct,npart[5])    ;; boundary
       j=0L
       for i=total(npart[0:4]),total(npart[0:5])-1 do begin
          s5[j].x = pos[0,i]
          s5[j].y = pos[1,i]
          s5[j].z = pos[2,i]
          s5[j].vx = vel[0,i]
          s5[j].vy = vel[1,i]
          s5[j].vz = vel[2,i]
          s5[j].ax = acce[0,i]
          s5[j].ay = acce[1,i]
          s5[j].az = acce[2,i]
          if massarr[1] ne 0 then begin
             s5[j].mass = massarr[1]
          endif else s5[j].mass = mass[i]
          s5[j].id = id[i]
          s5[j].pot = pot[i]
          j++
       endfor
    endif else s5=0

    if not keyword_set(silent) then print,'tpos = ',time
    ;;for i=0,10 do print,s1[i].vx,s1[i].vy,s1[i].vz
    ;;plot,pos[0,*],pos[1,*],psym=3,/isotropic

    if keyword_set(diag) then begin
       readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,datmass,datpot,skip=2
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
    finish:
    if keyword_set(headonly) then print,header
end








