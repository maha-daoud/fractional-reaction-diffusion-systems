function [M,K]=fem_matrices(mesh)
% Standard P1 mass and local Dirichlet stiffness matrices.
n=mesh.nn; t=mesh.t(1:mesh.nb,:); I=zeros(9*mesh.nb,1); J=I; m=I; k=I;
for e=1:mesh.nb
    ids=t(e,:); X=mesh.p(:,ids);
    B=[X(:,2)-X(:,1), X(:,3)-X(:,1)];
    G=B.'\[-1,1,0;-1,0,1];
    Me=(mesh.area(e)/12)*(ones(3)+eye(3));
    Ke=mesh.area(e)*(G.'*G);
    [ii,jj]=ndgrid(ids,ids);
    i=(9*(e-1)+1):(9*e);
    I(i)=ii(:); J(i)=jj(:); m(i)=Me(:); k(i)=Ke(:);
end
M=sparse(I,J,m,n,n); K=sparse(I,J,k,n,n);
M=M(mesh.nf,mesh.nf); K=K(mesh.nf,mesh.nf);
end
