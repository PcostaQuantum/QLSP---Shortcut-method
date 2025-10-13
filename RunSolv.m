function [e,cost1,cost2]=RunSolv(k,eta,gnorm,M,v,n)

normx=norm((M/norm(M))\(v/norm(v)));
[A2,b2]=Inc_Mb(M,v,gnorm,2^(n));


%block_encGt
%Gt=Block_G(A2,b2,n);

%polinomial
[P,l]=PolyGt(A2,b2,k,eta);

[B,dim_aux]=Bloc_Enc(P);

%Proj en
Projbn=zeros(2^n,1);
Projbn(2^n,2^n)=1;
Projbn=Projbn*Projbn';

%X-Op
X=[0,1;1,0];



%In_state
ket0=[1;0];
ket00=kron(ket0,ket0);
en=zeros(2^n,1);
en(2^n,1)=1;

In=kron(kron(ket0,ket00),en);

%Proj_ancila
Prj=kron(kron(ket0,ket00),eye(2^n))';


%Evolving_state
psi=(kron(kron(X,eye(2^2)),Projbn)+kron(eye(2^3),eye(2^n)-Projbn))*kron(eye(2^2),B)*In;


Act_Sol=(Prj*psi)/norm(Prj*psi);

szIn=size(Act_Sol);
Sol=zeros(szIn(1),1);


szv0=size(v);
Sol(1:szv0(1),1)=(M/norm(M))\(v/norm(v));

%error
e=norm(Sol/normx-Act_Sol);

%prob of success
phi=(Prj*psi);
prob=phi'*phi;

cost1=l;
cost2=l/prob;

end
