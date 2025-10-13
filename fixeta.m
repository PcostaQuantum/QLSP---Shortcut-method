n=7;%place the number of qubits
k=20;%Place the condition number
for inst=1:100
    [M,v]=randMat_gen(k,n-1,inst);%Random matrix generator
    [error(inst),cost1(inst),cost2(inst)]=RunSolv(k,eta,norm_sol,M,v,n);%eta is a parameter of the KP, norm_sol is the solution of the norm or a guess. 
end

