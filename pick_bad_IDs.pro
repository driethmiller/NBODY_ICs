pro pick_bad_IDs,filename,plot=plot

  read_gadget_combine,filename,s,nobj,tpos,iter
  getr,s,r
  logr = alog10(r)
  logrmax = max(logr)
  wh = where( logr ge 1.5, nwh )

  openw,1,'badIDs.dat'
  sID = s[wh]
  xID = sID.x
  yID = sID.y
  for ii = 0,n_elements(sID.x)-1 do begin
     printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,i)',$
            sID[ii].x,sID[ii].y,sID[ii].z,sID[ii].vx,sID[ii].vy,sID[ii].vz,sID[ii].mass,$
            sID[ii].pot,sID[ii].ID
  endfor
  close,1
  
  if keyword_set(plot) then begin
     win,800
     plot,s.x,s.y,psym=3
     oplot,xID,yID,psym=4,color='0000FF'x
  endif

end
