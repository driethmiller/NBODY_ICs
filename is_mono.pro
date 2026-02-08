pro is_mono,array,bad,monoinc,monodec,quiet=quiet

; check for monotonic properties
bad = 0

monoinc='yes'
monodec='yes'
for i=0L,n_elements(array)-2 do begin
   if (array[i+1] ge array[i]) then monoinc='yes'
   if (array[i+1] lt array[i]) then begin
      monoinc='no'
      bad=bad+1
      goto,ENDMONOINC
   endif
endfor
ENDMONOINC:

for i=0L,n_elements(array)-2 do begin
   if (array[i+1] le array[i]) then monodec='yes'
   if (array[i+1] gt array[i]) then begin
      monodec='no'
      bad=bad+1
      goto,ENDMONODEC
   endif
endfor
ENDMONODEC:

if not keyword_set(quiet) then begin
   print,'Monotonic increasing? ',monoinc
   print,'Monotonic decreasing? ',monodec
endif

;print,'bad=',bad

end
