function smoke_test
cfg=parameters('linear'); cfg.s1=1; cfg.s2=1; cfg.h=0.4;
cfg.tf=0.02; cfg.dt=0.01; cfg.store_results=false;
cfg=problem_definition(cfg);
a=solve_system(cfg);
cfg.solver='newton'; b=solve_system(cfg);
assert(max(abs(a.U(:)-b.U(:)))<1e-7 && max(abs(a.V(:)-b.V(:)))<1e-7)
assert(all(a.U(setdiff(1:a.mesh.nn,a.mesh.nf),:)==0,'all'))
assert(all(a.V(setdiff(1:a.mesh.nn,a.mesh.nf),:)==0,'all'))
cfg.s1=0.5; cfg.s2=0.75; cfg.solver='fixed_point'; cfg=problem_definition(cfg);
c=solve_system(cfg);
assert(all(isfinite(c.U(:))) && all(isfinite(c.V(:))) && abs(c.time(end)-cfg.tf)<1e-12)
assert(isfinite(c.error_u)&&isfinite(c.error_v))
disp('Smoke checks passed.')
end
