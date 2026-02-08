pro smooth_check,Ngb,yr

  read_gadget,'Gadget_ICs_snap2.gad',i0,i1,i2,i3,i4,i5,/snap2
  read_gadget,'snapshot_000',s0,s1,s2,s3,s4,s5,/snap2

  getr,s0,rs
  getr,i0,ri

  itesth = (3./(4.*!dpi) * i0.mass/i0.rho * Ngb)^(0.33333)
  stesth = (3./(4.*!dpi) * s0.mass/s0.rho * Ngb)^(0.33333)

  plot,ri,i0.h,psym=4,yra=[0,yr]
  oplot,ri,itesth,psym=4,symsize=0.5,color='0000FF'x

  oplot,rs,s0.h,psym=4
  oplot,rs,stesth,psym=4,symsize=0.5,color='00FF00'x

end
