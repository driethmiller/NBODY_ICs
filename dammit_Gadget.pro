pro dammit_Gadget,num

  intnum = num
  if (num lt 10) then begin
     num = '0'+strcompress(num,/remove_all)
  endif else num = strcompress(num,/remove_all)

  snapfile = 'snapshot_0'+num
  datfile = 'snap0'+num+'.dat'
  sdffile = 'SNAP.00'+num

  read_bin,snapfile,write=datfile,/acc,/pot
  spawn,'$NBODYHOME/make_NBODY_sdf.x snap0'+num+'.dat SNAP.00'+num
  time_analyze,'SNAP.',intnum,/singlefile
  print,'Finished with Gadget, dammit.'
end

pro Gadget_wrapper,start,stop

  for i=start,stop do begin
     q = i
     dammit_Gadget,q
  endfor
end

  
