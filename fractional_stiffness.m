function A=fractional_stiffness(mesh,s,abb_dir)
% Integral Dirichlet fractional stiffness. Singular element interactions
% use the published Acosta--Bersetche--Borthagaray quadrature routines.
% Distinct implementation of the pairwise assembly; ABB files are external.
if ~(isscalar(s)&&s>0&&s<1), error('Require 0<s<1.'); end
required={'data.mat','triangle_quad.m','comp_quad.m','vertex_quad.m','edge_quad.m'};
for k=1:numel(required)
    if ~isfile(fullfile(abb_dir,required{k}))
        error('Missing ABB dependency: %s. See README.',required{k});
    end
end
oldpath=path; cleanup=onCleanup(@() path(oldpath)); %#ok<NASGU>
addpath(abb_dir,'-begin');
D=load(fullfile(abb_dir,'data.mat'));
p=mesh.p; t=mesh.t; ar=mesh.area; A=zeros(mesh.nn);
% The reference triangle is 0 <= eta <= xi <= 1.
% Barycentric coordinates are (1-xi, xi-eta, eta).
Q=[1-D.p_T_6(:,1),D.p_T_6(:,1)-D.p_T_6(:,2),D.p_T_6(:,2)].';
% Recover the degree-4 normalized weights from the published tensor table:
% sum(phiA over the local 3x3 indices) is the product of reference weights.
W=reshape(sum(D.phiA,1),6,6);
w=sum(W,2);
assert(abs(sum(w)-0.25)<1e-8 && all(w>0),'Unexpected ABB quadrature data.')
w=w/sum(w);
P=cell(mesh.nt,1);
for m=1:mesh.nt
    P{m}=p(:,t(m,:))*Q;
end
% Pairwise integration over the meshed auxiliary disk, plus its complement.
for l=1:mesh.nb
    il=t(l,:); X=p(:,il); B=[X(:,2)-X(:,1), X(:,3)-X(:,2)];
    A(il,il)=A(il,il)+triangle_quad(B,s,D.tpsi1,D.tpsi2,D.tpsi3,ar(l),D.p_I)...
        +comp_quad(B,X(1,1),X(2,1),s,D.cphi,mesh.R,ar(l),D.p_I,D.w_I,D.p_T_12);
    for m=l+1:mesh.nt
        im=t(m,:); common=intersect(il,im);
        switch numel(common)
            case 0
                dx=P{l}(1,:).'-P{m}(1,:);
                dy=P{l}(2,:).'-P{m}(2,:);
                Wxy=(w*w.').*(dx.^2+dy.^2).^(-1-s);
                L=[Q*diag(sum(Wxy,2))*Q.', -Q*Wxy*Q.';...
                    -Q*Wxy.'*Q.', Q*diag(sum(Wxy,1))*Q.'];
                ids=[il,im]; L=2*ar(l)*ar(m)*L;
            case 1
                ids=[common,il(il~=common),im(im~=common)];
                L=2*vertex_quad(il,im,common,p,s,D.vpsi1,D.vpsi2,ar(l),ar(m),D.p_cube);
            case 2
                diffnodes=[setdiff(il,im),setdiff(im,il)];
                ids=[il(il~=diffnodes(1)),diffnodes];
                L=2*edge_quad(il,im,diffnodes,p,s,D.epsi1,D.epsi2,D.epsi3,D.epsi4,D.epsi5,ar(l),ar(m),D.p_cube);
            otherwise
                error('Duplicate triangles.')
        end
        A(ids,ids)=A(ids,ids)+L;
    end
end
cns=s*2^(2*s-1)*gamma(1+s)/(pi*gamma(1-s));
A=cns*A(mesh.nf,mesh.nf);
asym=norm(A-A.','fro')/max(norm(A,'fro'),eps);
assert(asym<1e-10 && all(isfinite(A(:))),'Invalid fractional stiffness matrix.')
A=(A+A.')/2;
end
