pro read_all

readcol,'PLUMMER_vir_vs_scale.dat',format='d,d',PLUMMER_a,PLUMMER_a_percent
readcol,'NFW_vir_vs_scale.dat',format='d,d',NFW_a,NFW_a_percent
readcol,'HERNQUIST_vir_vs_scale.dat',format='d,d',HERNQUIST_a,HERNQUIST_a_percent

readcol,'PLUMMER_vir_vs_raniso10.dat',format='d,d',PLUMMER_raniso,PLUMMER_r_percent
readcol,'NFW_vir_vs_raniso10.dat',format='d,d',NFW_raniso,NFW_r_percent
readcol,'HERNQUIST_vir_vs_raniso10.dat',format='d,d',HERNQUIST_raniso,HERNQUIST_r_percent

readcol,'PLUMMER_vir_vs_raniso1.dat',format='d,d',PLUMMER_raniso1,PLUMMER_r_percent1
readcol,'NFW_vir_vs_raniso1.dat',format='d,d',NFW_raniso1,NFW_r_percent1
readcol,'HERNQUIST_vir_vs_raniso1.dat',format='d,d',HERNQUIST_raniso1,HERNQUIST_r_percent1


colors,red,pink,gold,yellow,mint,green,bluegreen,cyan,superblue,blue,indigo,lavender,magenta,purple

window,xsi=1000,ysi=1000
!p.multi=[0,2,2]

plot,PLUMMER_a,PLUMMER_a_percent,title='Virial Accuracy with Scale Radius (Isotropic)',$
     xtitle='Scale Radius a',ytitle='Virial Equilibrium Percentage',charsize=1.5
oplot,NFW_a,NFW_a_percent,color=red
oplot,HERNQUIST_a,HERNQUIST_a_percent,color=superblue
XYOutS,0.35,0.65,/Normal,'Plummer',charsize=1.5
XYOutS,0.35,0.63,/Normal,'NFW',charsize=1.5,color=red
XYOutS,0.35,0.61,/Normal,'Hernquist',charsize=1.5,color=superblue

plot,PLUMMER_raniso,PLUMMER_r_percent,title='Virial Accuracy with Anisotropy Radius',$
     xtitle='Anisotropy Radius r_aniso',ytitle='Virial Equilibrium Percentage',charsize=1.5,$
     xra=[0,400],yra=[0,110]
oplot,NFW_raniso,NFW_r_percent,color=red
oplot,HERNQUIST_raniso,HERNQUIST_r_percent,color=superblue
XYOutS,0.85,0.65,/Normal,'Plummer',charsize=1.5
XYOutS,0.85,0.63,/Normal,'NFW',charsize=1.5,color=red
XYOutS,0.85,0.61,/Normal,'Hernquist',charsize=1.5,color=superblue
XYOutS,0.8,0.59,/Normal,'Scale Radius = 10',charsize=1.5

plot,PLUMMER_raniso1,PLUMMER_r_percent1,title='Virial Accuracy with Anisotropy Radius',$
     xtitle='Anisotropy Radius r_aniso',ytitle='Virial Equilibrium Percentage',charsize=1.5,$
     xra=[0,400],yra=[0,110]
oplot,NFW_raniso1,NFW_r_percent1,color=red
oplot,HERNQUIST_raniso1,HERNQUIST_r_percent1,color=superblue
XYOutS,0.35,0.15,/Normal,'Plummer',charsize=1.5
XYOutS,0.35,0.13,/Normal,'NFW',charsize=1.5,color=red
XYOutS,0.35,0.11,/Normal,'Hernquist',charsize=1.5,color=superblue
XYOutS,0.31,0.09,/Normal,'Scale Radius = 1',charsize=1.5



!p.multi=[0,1,1]
end
