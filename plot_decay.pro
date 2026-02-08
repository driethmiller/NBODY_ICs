pro plot_decay
  readcol,'densprofile_.1rvir.dat',r1,rho1
  readcol,'densprofile_.2rvir.dat',r2,rho2
  readcol,'densprofile_.3rvir.dat',r3,rho3
  readcol,'densprofile_1.d10rvir.dat',r4,rho4

  plot,r1,rho1,/xlog,/ylog,thick=2,xstyle=1,charsize=1.5,$
       xtitle='radius',ytitle='density'
  oplot,r2,rho2,thick=2,color='0000FF'x
  oplot,r3,rho3,thick=2,color='00FF00'x
  oplot,r4,rho4,thick=2,color='FF0000'x

  XYOutS,0.11,0.22,/normal,'rdecay = 0.1 rvir',charsize=1.5
  XYOutS,0.11,0.19,/normal,'rdecay = 0.2 rvir',charsize=1.5,color='0000FF'x
  XYOutS,0.11,0.16,/normal,'rdecay = 0.3 rvir',charsize=1.5,color='00FF00'x
  XYOutS,0.11,0.13,/normal,'rdecay = 1.d10 rvir',charsize=1.5,color='FF0000'x

  dens = (1./(2*!dpi)) * 1 / ( r4*(r4 + 1)^3 )

  oplot,r4,dens,thick=2,color='00FFFF'x

end
