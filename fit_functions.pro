pro polynom,X,A,F,pder
  n = n_elements(x)
  diff = x[n-1]-x[n-2]
  maxx = max(x)+2*diff
  F = A[0] + A[1]*X^(A[2]) + A[3]*(1/(maxx-X))^(A[4])

  if n_params() ge 4 then begin
     dFdA0 = replicate(1.d0,n_elements(X))
     dFdA1 = X^(A[2])
     dFdA2 = A[1] * alog(X) * x^(A[2])
     dFdA3 = (maxx-X)^(A[2])
     dFdA4 =  A[1]*(maxx-X)^(A[2]) * alog(1.d0/(maxx-X))

     pder = [[dFdA0], [dFdA1], [dFdA2], [dFdA3], [dFdA4]]
  endif
end

pro polynom3,X,A,F,pder
  n = n_elements(x)
  diff = x[n-1]-x[n-2]
  maxx = max(x)+2*diff
  F = A[0] + A[1]* (X+A[2]) + A[3]*(X+A[2])^2 + A[4]*(X+A[2])^3

  if n_params() ge 4 then begin
     dFdA0 = replicate(1.d0,n_elements(X))
     dFdA1 = X+A[2]
     dFdA2 = A[1] + 2*A[3]*(X+A[2]) + 3*A[4]*(X+A[2])^2
     dFdA3 = (X+A[2])^2
     dFdA4 = (X+A[2])^3

     pder = [[dFdA0], [dFdA1], [dFdA2], [dFdA3], [dFdA4]]
  endif
end


pro linear,X,A,F,pder
  F= A[0] + A[1]*X

  if n_params() ge 4 then begin
     dFdA0 = replicate(1.d0,n_elements(X))
     dFdA1 = X
  endif
end

  

pro expfit,X,A,F,pder
  F = A[0] + A[1]*exp(A[2]*X)

    if n_params() ge 4 then begin
     dFdA0 = replicate(1.d0,n_elements(X))
     dFdA1 = exp(A[2]*X)
     dFdA2 = A[1] * exp(A[2]*X) * X

     pder = [[dFdA0], [dFdA1], [dFdA2]]
  endif

 end

pro d1,X,A,F,pder
  D = double(A[0])
  gamma = double(A[1])
  rhonorm = double(A[2])
  C = double(A[3])

  F = rhonorm/D * (gamma/(2.-gamma)) * ((C-X)/D)^(-2./(2.-gamma))
  
  if n_params() ge 4 then begin
     dFdA0 = F/D*(2./(2-gamma)-1)
     dFdA1 = F*(1./gamma+1./(2-gamma)-2.*alog((C-X)/D)*(2.-gamma)^2)
     dFdA2 = F / rhonorm
     dFdA3 = -2./(2-gamma) / (C-X) * F

     pder = [[dFdA0], [dFdA1], [dFdA2], [dFdA3]]
  endif
end

pro d2,X,A,F,pder
  D = A[0]
  gamma = A[1]
  rhonorm = A[2]
  C = A[3]
  
  F = rhonorm/D^2 * (2.*gamma/(2.-gamma)^2) * ((C-X)/D)^((gamma-4.)/(2-gamma))

  if n_params() ge 4 then begin
     dFdA0 = F/D * (-2. - (gamma-4.)/(2.-gamma))
     dFdA1 = F * (1./gamma + 2./(2.-gamma) + alog((C-X)/D)*((5.*gamma-12)/(2.-gamma)^2))
     dFdA2 = F / rhonorm
     dFdA3 = F * ((gamma-4.)/(2.-gamma) / (C-X))

     pder = [[dFdA0], [dFdA1], [dFdA2], [dFdA3]]
  endif

end


pro get_b,x,y,b,m
  n = n_elements(x)
  n4 = fix(float(n)/4.)
  x2 = x[n4]
  x1 = x[0]
  y2 = y[n4]
  y1 = y[0]

  m = (y2-y1)/(x2-x1)
  b = y1-m*x1
end
