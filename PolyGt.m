function [P,l]=PolyGt(A,b,k,eta)

sz=size(b);
Q=(eye(sz(1))-b*b')*A;
[U,S,V]=svd(Q);

[K,l]=Poly(S,k,eta);


Knew=diag(diag(K));


P=V*Knew*V';

end

