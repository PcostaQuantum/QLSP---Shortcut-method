function [A2,b2]=Inc_Mb(A,b,t,pos)

%doubling the matrix A and b 
sz=size(A);



A2=A/norm(A);
A2(pos,pos)=1/t;
A2=A2/norm(A2);


b2=(b/norm(b));
b2(pos)=1;
b2=1/sqrt(2)*b2;

end
