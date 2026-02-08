pro courant,filename,npoly

  gamma = 5./3.

  openr,1,'gas.dat'
  readf,1,nobj
  readf,1,Cdave
  readf,1,Kpoly
  close,1

  read_gadget,filename,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2

  PR = Kpoly * s0.rho^(1. + 1./npoly)
  c = sqrt(gamma * PR / s0.rho)

  getr,s0,r
  
  tcross = r/c

  plot,r,tcross,psym=4,title='Courant Conditions',xtitle='r',$
       ytitle='Sound Crossing Time',charsize=1.5,/xlog,/ylog
  oplot,r,tcross,psym=4,color='0000FF'x

  XYOutS,0.3,0.8,/normal,'Press = Kpoly * rho^(1+1/npoly)',charsize=1.5
  XYOutS,0.3,0.77,/normal,'vsound = sqrt(adindex * Press / rho)',charsize=1.5
  XYOutS,0.3,0.74,/normal,'tcross = r/vsound',charsize=1.5

end
