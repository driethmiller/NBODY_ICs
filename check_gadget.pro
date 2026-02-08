pro check_gadget,iter,target,wiggle,dens=dens,press=press,readfile=readfile,$
                 xlog=xlog,ylog=ylog,yra=yra,xra=xra,nbins=nbins,nolabel=nolabel,$
                 psplot=psplot

  if not keyword_set(readfile) then readfile='snapshot_000'
  read_gadget,readfile,s0,s1,s2,s3,s4,s5,/snap2

  if (iter lt 10) then begin
     fullfile='snapshot_00'+strcompress(iter,/remove_all)
     outfile='00'+strcompress(iter,/remove_all)+'.eps'
  endif else if (iter lt 100) then begin
     fullfile='snapshot_0'+strcompress(iter,/remove_all)
     outfile='0'+strcompress(iter,/remove_all)+'.eps'
  endif else begin
     fullfile='snapshot_'+strcompress(iter,/remove_all)
     outfile=strcompress(iter,/remove_all)+'.eps'
  endelse

  if keyword_set(dens) then outfile='dens_'+outfile
  if keyword_set(press) then outfile='press_'+outfile

  read_gadget,fullfile,f0,f1,f2,f3,f4,f5,tpos,iteration,/snap2

  getr,s0,rs
  getr,f0,rf

  if keyword_set(psplot) then begin
     device,decompose=0
     loadct,39
     set_plot,'ps'
     device,file=outfile,/encapsulated,/color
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
     shade=red
     labsize=1.0
     yoff=0.04
     basecolor='Black'
  endif else begin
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
     labsize=1.5
     yoff=0
     basecolor='White'
  endelse

  
  if not keyword_set(nbins) then nbins = n_elements(s0.x) / 10

  if keyword_set(dens) then begin
     plot,rs,s0.rho,psym=4,title='SPH Gas Density Comparison',$
          xtitle='r (kpc)',$
          ytitle='Mass Density (1e10 Msun / kpc^3)',$
          charsize=1.5,xlog=xlog,ylog=ylog,yra=yra,xra=xra,xstyle=1,ystyle=1
     oplot,rf,f0.rho,psym=4,color=red
     if not keyword_set(nolabel) then begin
        XYOutS,0.5,0.90-yoff,/normal,basecolor+': My ICs (structure tags)',charsize=labsize
        XYOutS,0.5,0.86-yoff,/normal,'Red: Gadget Dump @ Time '+strcompress(tpos,/remove_all),$
            color=red,charsize=labsize
        XYOutS,0.6,0.82-yoff,/normal,'(structure tags)',color=red,charsize=labsize
     endif
     dens_bin,fullfile,nbins,aver,averho,avePr,binrho
     if not keyword_set(psplot) then oplot,aver,averho,psym=4,color=green
     if not keyword_set(nolabel) and not keyword_set(psplot) then begin
        XYOutS,0.5,0.78,/normal,'Green: Gadget Dump @ Time '+strcompress(tpos,/remove_all),$
               color=green,charsize=1.5
        XYOutS,0.6,0.74,/normal,'(binned physical mass density)',color=green,charsize=1.5
     endif 

     if not keyword_set(psplot) then oplot,aver,binrho,psym=4,color=superblue

     if not keyword_set(nolabel) and not keyword_set(psplot) then begin
        XYOutS,0.2,0.3,/normal,'Blue: Gadget Dump @ Time '+strcompress(tpos,/remove_all),$
               color=superblue,charsize=1.5
        XYOutS,0.3,0.27,/normal,'(binned structure tags)',color=superblue,charsize=1.5
     endif 

     ;XYOutS,0.5,0.7,/normal,'Target # Neighbors: '+strcompress(target,/remove_all),$
     ;       charsize=1.5
     ;XYOutS,0.5,0.67,/normal,'Allowed +- '+strcompress(wiggle,/remove_all),$
     ;       charsize=1.5

  endif

  if keyword_set(press) then begin
     dens_bin,fullfile,nbins,aver,averho,avePr
     Pr =  f0.u * (5./3. - 1.) * f0.rho
     Pr_ICs = s0.u * (5./3. - 1.) * s0.rho
     openr,1,'gas.dat'
     readf,1,ngas_part,Kpoly,npoly,Cpoly
     close,1
     polyPr = Kpoly * s0.rho^(1.+1./npoly)

     plot,rs,polyPr,psym=4,title='SPH Gas Pressure Comparison',$
          xtitle='r (kpc)',ylog=ylog,xlog=xlog,$
          ytitle='Pressure (1e10 Msun kpc^-1 (5.7 Myrs)^-2 )',$
          charsize=labsize,yra=yra,xra=xra,xstyle=1,ystyle=1
     oplot,rf,Pr,psym=4,color=red
     if not keyword_set(psplot) then oplot,aver,avePr,psym=4,color=green
     oplot,rs,polyPr,psym=4
     if not keyword_set(psplot) then oplot,rs,Pr_ICs,psym=4,symsize=0.3,color=blue
     if not keyword_set(psplot) then oplot,aver,avePr,psym=4,color=green

     if not keyword_set(nolabel) then begin
        XYOutS,0.4,0.81+yoff,/normal,basecolor+': Theoretical Pressure (from Kpoly)',charsize=labsize
        XYOutS,0.4,0.77+yoff,/normal,'Red: Gadget Pressures at time '+strcompress(tpos,/remove_all),$
               color=red,charsize=labsize
        if not keyword_set(psplot) then XYOutS,0.4,0.73,/normal,'Green: Binned Gadget Pressures',$
                                               charsize=labsize,color=green
        if not keyword_set(psplot) then XYOutS,0.4,0.69,/normal,'Blue: Pressure from ICs',$
                                               charsize=labsize,color=blue
     endif 

  endif
  
  if keyword_set(psplot) then begin
     device,/close
     set_plot,'x'
     loadct,0
  endif


end
