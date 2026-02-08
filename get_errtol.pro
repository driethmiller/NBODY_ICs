pro get_errtol,desired_tol

  if n_elements(desired_tol eq 0) then desired_tol = 1.d-5

  readsdf,'NBODY.sdf',s,nobj,/nbody
  getr,s,r

  errtol = desired_tol * max(r)^2/total(s.mass)

  wh = where(r lt exp(-1.0)*max(r),nwh)
  rmax = max(r[wh])
  n = nwh / (4./3. * !dpi * rmax^3)

  ave_rad = n^(-0.333333)

  print,'Set errtol to: ',errtol
  print,'Ave particle separation: ',ave_rad

  getv,s,v
  vmax = max(abs(v))
  print,'Max particle velocity: ',vmax
  
  readcol,'ctl_nbody.ctl',format='a,a,a,a',type,val,junk,number,/silent
  wh1 = where(val eq 'epsilon',nwh1)
  if (nwh1 ne -1) then eps = number[wh1]
  wh2 = where(val eq 'dt',nwh2)
  if (nwh2 ne -1) then dt = number[wh2]

  dtmax = eps / vmax
  print,'Your dt: ',dt
  print,'dt crossing time: ',dtmax



end
