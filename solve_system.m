function sol=solve_system(cfg)
% Crank-Nicolson with a converged Picard or damped Newton solve.
validateattributes([cfg.s1,cfg.s2],{'numeric'},{'real','finite','positive','<=',1});
validateattributes([cfg.d1,cfg.d2,cfg.dt,cfg.tf,cfg.tol],{'numeric'},{'real','finite','positive'});
validateattributes(cfg.maxit,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.save_every,{'numeric'},{'scalar','integer','positive'});
assert(any(strcmp(cfg.solver,{'fixed_point','newton'})), 'Unknown nonlinear solver.');
mesh=disk_mesh(cfg.h,cfg.mesh_method);
[M,K]=fem_matrices(mesh);
if cfg.s1==1, A1=K; else, A1=fractional_stiffness(mesh,cfg.s1,cfg.abb_dir); end
if cfg.s2==cfg.s1, A2=A1;
elseif cfg.s2==1, A2=K;
else, A2=fractional_stiffness(mesh,cfg.s2,cfg.abb_dir); end
[w,Q]=triangle_rule(cfg.quadrature);
nf=mesh.nf; n=numel(nf); xy=mesh.p(:,nf);
u=cfg.u0(xy(1,:).',xy(2,:).'); v=cfg.v0(xy(1,:).',xy(2,:).');
if isscalar(u), u=u+zeros(n,1); end
if isscalar(v), v=v+zeros(n,1); end
assert(numel(u)==n && numel(v)==n && isreal(u) && isreal(v) && ...
    all(isfinite(u(:))) && all(isfinite(v(:))),'Invalid initial data.')
u=u(:); v=v(:);
nsteps=ceil(cfg.tf/cfg.dt); time=min((0:nsteps)*cfg.dt,cfg.tf);
% Remove a possible duplicate endpoint from floating-point arithmetic.
time=unique(time); nsteps=numel(time)-1;
saveid=unique([1:cfg.save_every:nsteps+1,nsteps+1]);
U=zeros(mesh.nn,numel(saveid)); V=U;
U(nf,1)=u; V(nf,1)=v; idx=2;
history=zeros(nsteps+1,4);
history(1,:)=[0,norm(u,inf),norm(v,inf),0];
F=@(tt,x,y,z,r) cfg.F(z,r)+cfg.f(tt,x,y);
G=@(tt,x,y,z,r) cfg.G(z,r)+cfg.g(tt,x,y);
fun=@(tn,z,r) reaction(mesh,tn,z,r,F,G,w,Q);
lastdt=-1;
for j=1:nsteps
    dt=time(j+1)-time(j);
    if abs(dt-lastdt)>16*eps(max(dt,1))
        L1=M+0.5*dt*cfg.d1*A1; L2=M+0.5*dt*cfg.d2*A2;
        S1=M-0.5*dt*cfg.d1*A1; S2=M-0.5*dt*cfg.d2*A2;
        C1=chol(L1); C2=chol(L2); lastdt=dt;
    end
    [b1,b2]=fun(time(j),u,v);
    rhs1=S1*u+0.5*dt*b1; rhs2=S2*v+0.5*dt*b2;
    residual=@(z) step_residual(z,L1,L2,rhs1,rhs2,fun,time(j+1),dt,n);
    z=[u;v]; scale=max(1,norm([rhs1;rhs2],inf));
    for it=0:cfg.maxit
        r=residual(z);
        if norm(r,inf)<=cfg.tol*scale, break; end
        if it==cfg.maxit
            error('Nonlinear solve failed at t=%g; reduce dt or change solver.',time(j+1))
        end
        if strcmp(cfg.solver,'fixed_point')
            [b1,b2]=fun(time(j+1),z(1:n),z(n+1:end));
            z=[C1\(C1.'\(rhs1+0.5*dt*b1));C2\(C2.'\(rhs2+0.5*dt*b2))];
        elseif strcmp(cfg.solver,'newton')
            % Numerical Jacobian, appropriate for small demonstration meshes.
            J=zeros(2*n);
            for k=1:2*n
                dz=sqrt(eps)*max(1,abs(z(k)));
                zp=z; zp(k)=zp(k)+dz;
                J(:,k)=(residual(zp)-r)/dz;
            end
            delta=-(J\r);
            accepted=false;
            for k=0:15
                trial=z+2^(-k)*delta;
                try
                    rt=residual(trial);
                    if norm(rt,inf)<norm(r,inf), z=trial; accepted=true; break; end
                catch
                    % Reject nonfinite or otherwise invalid trial states.
                end
            end
            if ~accepted, error('Newton line search failed at t=%g.',time(j+1)); end
        else
            error('Unknown nonlinear solver.')
        end
        if ~isreal(z)||any(~isfinite(z)), error('Nonfinite nonlinear iterate.'); end
    end
    u=z(1:n); v=z(n+1:end);
    history(j+1,:)=[time(j+1),norm(u,inf),norm(v,inf),it];
    if idx<=numel(saveid) && j+1==saveid(idx)
        U(nf,idx)=u; V(nf,idx)=v; idx=idx+1;
    end
end
sol=struct('mesh',mesh,'time',time(saveid),'U',U,'V',V,'history',history);
sol.error_u=NaN; sol.error_v=NaN;
if ~isempty(cfg.uex) && ~isempty(cfg.vex)
    sol.error_u=l2_error(mesh,U(:,end),@(x,y) cfg.uex(time(end),x,y));
    sol.error_v=l2_error(mesh,V(:,end),@(x,y) cfg.vex(time(end),x,y));
end
fprintf('T = %.6g, ||u_h||_inf = %.6g, ||v_h||_inf = %.6g\n',time(end),norm(u,inf),norm(v,inf));
if isfinite(sol.error_u)
    fprintf('L2 errors: u = %.6e, v = %.6e\n',sol.error_u,sol.error_v);
end
if cfg.store_results
    if ~exist(cfg.output_dir,'dir'), mkdir(cfg.output_dir); end
    save(fullfile(cfg.output_dir,'solution.mat'),'sol','cfg');
    writematrix(history,fullfile(cfg.output_dir,'norm_history.csv'));
end
end

function [b1,b2]=reaction(mesh,tn,z,r,F,G,w,Q)
U=zeros(mesh.nn,1); V=U; U(mesh.nf)=z; V(mesh.nf)=r;
b1=assemble_load(mesh,F,tn,U,V,w,Q);
b2=assemble_load(mesh,G,tn,U,V,w,Q);
end
function r=step_residual(z,L1,L2,rhs1,rhs2,fun,tn,dt,n)
[b1,b2]=fun(tn,z(1:n),z(n+1:end));
r=[L1*z(1:n)-rhs1-0.5*dt*b1;L2*z(n+1:end)-rhs2-0.5*dt*b2];
end
