pro phase_space_evolution,filename,firstnum,lastnum,$
                          xra=xra,yra=yra,save_mov=save_mov,gas=gas,$
                          xlog=xlog

  if not keyword_set(save_mov) then  window,xsi=800,ysi=500,xpos=1500

  if not keyword_set(gas) then begin
     openr,1,'nbody.dat'
     readf,1,npart,tpos,iter,G
     npart = long(npart)
     iter = long(iter)
     readf,1,alpha,beta,gamma,raniso,rho0,rvir
     close,1
     readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot0,skip=2
     r0 = sqrt(x^2+y^2+z^2)
     a = 1.
     G = 1.
                                ;pot = 2. * !dpi * rho0 * G * a^3 / (r0+a) ; for Hernquist.
     pot = 4. * !dpi * rho0 * a^3 * G/ r0 * alog((r0+a)/a) ; for NFW
  endif
  
  outdir = "phase_space_mov"
  if keyword_set(xlog) then outdir="log_"+outdir

  if keyword_set(save_mov) then begin
     device,decompose=0
     loadct,39
     set_plot,'ps'
     sym=ext_plotsym(/circle,/fill,scale=0.3)
     red=254
     orange=225
     gold=215
     yellow=200
     green=160
     mint=120
     superblue=90
     blue=70
     indigo=50
     purple=30
     spawn,'mkdir '+outdir
     shade=red
  endif else begin
     sym=3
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
     shade=superblue
  endelse
  

  for i=long(firstnum),lastnum do begin

     if i lt 10 then begin
        file = filename+'00'+strcompress(i,/remove_all)
        outfile = 'phase_space_mov/00'+strcompress(i,/remove_all)+'.eps'
     endif
     if i ge 10 then begin
        file = filename+'0'+strcompress(i,/remove_all)
        outfile = 'phase_space_mov/0'+strcompress(i,/remove_all)+'.eps'
     endif
     if i ge 100 then begin
        file = filename+strcompress(i,/remove_all)
        outfile = 'phase_space_mov/'+strcompress(i,/remove_all)+'.eps'
     endif

     if keyword_set(xlog) then outfile='log_'+outfile

     read_gadget,file,s0,s1,s2,s3,s4,s5,tpos,iter,header
     if keyword_set(gas) then begin
        s = s0
     endif else s=s1
     getr,s,r
     if keyword_set(gas) then begin
        wh = where(r gt 0,nwh)
     endif else wh = where(r gt 20,nwh)

     x = s[wh].x
     y = s[wh].y
     z = s[wh].z
     vx = s[wh].vx
     vy = s[wh].vy
     vz = s[wh].vz
     mass = s[wh].mass
     if not keyword_set(gas) then spot = s[wh].pot
     r = sqrt(x^2+y^2+z^2)

     vr = dblarr(nwh)
     for j=0L,n_elements(r)-1 do begin
        rhat = [x[j],y[j],z[j]]/r[j]
        v = [vx[j],vy[j],vz[j]]
        vr[j] = dot3d(v,rhat)
     endfor

     if keyword_set(save_mov) then begin
        device,file=outfile,/encapsulated,/color
     endif

     
     if i eq 0 and not keyword_set(gas) then begin
        KE = 0.5 * (vx^2+vy^2+vz^2) * mass
        PE = - 0.5 * mass * spot
        BE = KE + PE
        wh2 = where( ((max(BE)-BE)/max(BE) lt .2) and (vr lt 0))
        identlist = s[wh2].id
        print,identlist
     endif

     plot,r,vr,psym=sym,xtitle='radius (kpc)',ytitle='Radial velocity (kpc / 5.7 Myr)',$
          title=file,yra=yra,xra=xra,charsize=1.5,/nodata,xlog=xlog
     oplot,r,vr,psym=sym,color=shade
     
     ;;oplot,r[wh2],vr[wh2],psym=4,color='0000FF'x
     ;;wh3 = where(intersect(s[wh].id,identlist))
     ;;oplot,r[wh3],vr[wh3],psym=4,color='0000FF'x
     empty
     if not keyword_set(gas) then begin
        oplot,r0,sqrt(2.*pot),color=red
        oplot,r0,-sqrt(2.*pot),color=red
        oplot,[rvir,rvir],yra,color=green
        XYOutS,0.6,0.2,'Potential Envelope',color=red,/normal,charsize=1.5
        XYOutS,0.6,0.16,'Virial Radius',color=green,/normal,charsize=1.5
     endif
     
     XYOutS,0.43,0.87,'Time = '+strcompress(tpos,/remove_all),/normal,charsize=1.5

     ;;if keyword_set(save_mov) then begin
     ;;   write_tiff,outfile,tvrd(0,0,800,500,true=1),orientation=0
     ;;endif

     wait,1
  endfor

  if keyword_set(save_mov) then begin
     device,/close
     set_plot,'x'
     loadct,0
     spawn,"eps2jpg "+outdir
  endif


end
