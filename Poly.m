function [K,l]=Poly(x,k,eta)

l=ceil(k/2*log(2/eta));

K=(2*chebyshevT(l,(1+1/k^2-2*x^2)/(1-1/k^2))+2)/(chebyshevT(l,(1+1/k^2)/(1-1/k^2))+1)-1;

end