function b=assemble_load(mesh,fun,tn,U,V,w,Q)
% Integrate fun(t,x,y,u_h,v_h) against the P1 test functions.
t=mesh.t(1:mesh.nb,:); x=mesh.p(1,:); y=mesh.p(2,:);
X=x(t)*Q; Y=y(t)*Q;
Uq=U(t)*Q; Vq=V(t)*Q;
fq=fun(tn,X,Y,Uq,Vq);
if isscalar(fq), fq=fq+zeros(size(X)); end
if ~isequal(size(fq),size(X)) || ~isreal(fq) || any(~isfinite(fq(:)))
    error('Reaction/source must return finite real values matching the input size.')
end
local=mesh.area(1:mesh.nb).*((fq.*w.')*Q.');
allb=accumarray(t(:),local(:),[mesh.nn,1]);
b=allb(mesh.nf);
end
