  A = [ -47.145075, 46.51608, 0.039274643, 2.5210603, 0.22078262]

  n = n_elements(x)
  diff = x[n-1]-x[n-2]
  maxx = max(x)+2*diff
  F = A[0] + A[1]*X^(A[2]) + A[3]*(1/(maxx-X))^(A[4])

  oplot,x,F,color='00FF00'x
