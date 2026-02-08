pro read_gadget_combine,filename,s,nobj,tpos,iter

  ;; Read the Gadget dump, combine all types of particles into one structure.

  read_gadget,filename,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2

  if (size(s0,/dimensions) gt 0) then begin
     s = [s0]
     if (size(s1,/dimensions) gt 0) then s = [s,s1]
     if (size(s2,/dimensions) gt 0) then s = [s,s2]
     if (size(s3,/dimensions) gt 0) then s = [s,s3]
     if (size(s4,/dimensions) gt 0) then s = [s,s4]
     if (size(s5,/dimensions) gt 0) then s = [s,s5]
  endif else if (size(s1,/dimensions) gt 0) then begin
     s = [s1]
     if (size(s2,/dimensions) gt 0) then s = [s,s2]
     if (size(s3,/dimensions) gt 0) then s = [s,s3]
     if (size(s4,/dimensions) gt 0) then s = [s,s4]
     if (size(s5,/dimensions) gt 0) then s = [s,s5]
  endif else if (size(s2,/dimensions) gt 0) then begin
     s = [s2]
     if (size(s3,/dimensions) gt 0) then s = [s,s3]
     if (size(s4,/dimensions) gt 0) then s = [s,s4]
     if (size(s5,/dimensions) gt 0) then s = [s,s5]
  endif else if (size(s3,/dimensions) gt 0) then begin
     s = [s3]
     if (size(s4,/dimensions) gt 0) then s = [s,s4]
     if (size(s5,/dimensions) gt 0) then s = [s,s5]
  endif else if (size(s4,/dimensions) gt 0) then begin
     s = [s4]
     if (size(s5,/dimensions) gt 0) then s = [s,s5]
  endif else if (size(s5,/dimensions) gt 0) then begin
     s = [s5]
  endif else print,'ERROR: There are no particles in this data file.'
  nobj = size(s,/n_elements)

end

