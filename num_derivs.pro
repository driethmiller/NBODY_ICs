function num_derivs,x,y

  nx = n_elements(x)
  ny = n_elements(y)
  if (nx ne ny) then begin
     print,'Must have equal number of elements in x and y!'
     stop
  endif

  dydx = dblarr(nx)

  for i=0L,nx-2 do begin
     dydx[i] = (y[i+1] - y[i]) / (x[i+1] - x[i])
  endfor

  ;; Set the final dydx point as a linear extrapolation from the
  ;; previous two.

  m = (dydx[nx-3] - dydx[nx-2]) / (x[nx-3] - x[nx-2])
  dydx[nx-1] = m * (x[nx-1] - x[nx-2]) + dydx[nx-2]

  return,dydx

end



function num_int,x,dydx,C

  nx = n_elements(x)
  ny = n_elements(dydx)
  if (nx ne ny) then begin
     print,'Must have equal number of elements in x and y!'
     stop
  endif
  
  y = dblarr(nx)

  for i=0L,nx-2 do begin
     dx = x[i+1] - x[i]
     if i gt 0 then begin
        y[i] = (dydx[i] + dydx[i+1])/2.d0 * dx + y[i-1]
     endif else y[i] = (dydx[i] + dydx[i+1])/2.d0 * dx
  endfor

  m = (y[nx-3] - y[nx-2]) / (x[nx-3] - x[nx-2])
  y[nx-1] = m * (x[nx-1] - x[nx-2]) + y[nx-2]

  y += C

  return,y

end
