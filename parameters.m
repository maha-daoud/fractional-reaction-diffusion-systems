function cfg = parameters(example)
%PARAMETERS Define a two-component problem on the unit disk.
if nargin==0, example='polynomial'; end
cfg.example=lower(char(example));
cfg.s1=0.75; cfg.s2=0.75;
cfg.d1=1; cfg.d2=2;
cfg.beta=3;
cfg.h=0.25; cfg.dt=0.01; cfg.tf=0.5;
cfg.tol=1e-10; cfg.maxit=100; cfg.solver='fixed_point';
cfg.output_dir='results'; cfg.save_every=1;
cfg.quadrature='degree5';
cfg.abb_dir=fullfile(fileparts(mfilename('fullpath')),'external','abb');
cfg.mesh_method='rings'; % 'rings' (base MATLAB) or 'pde' (PDE Toolbox)
cfg.store_results=true;
cfg=problem_definition(cfg);
end
