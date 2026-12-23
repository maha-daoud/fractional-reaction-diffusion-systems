function convergence_test
% Spatial study of the manufactured example. Set dt small enough that
cfg=parameters('polynomial'); cfg.beta=2; cfg.tf=0.1; cfg.dt=0.001;
cfg.s1=0.75; cfg.s2=0.75; cfg=problem_definition(cfg);
cfg.store_results=false; cfg.save_every=100000;
hs=[1/3,1/5,1/7]; errors=zeros(numel(hs),2);
for i=1:numel(hs)
    cfg.h=hs(i); sol=solve_system(cfg);
    errors(i,:)=[sol.error_u,sol.error_v];
end
rates=nan(size(errors));
for j=2:numel(hs)
    rates(j,:)=log(errors(j-1,:)./errors(j,:))/log(hs(j-1)/hs(j));
end
disp(table(hs(:),errors(:,1),errors(:,2),rates(:,1),rates(:,2),...
    'VariableNames',{'h_target','error_u','error_v','rate_u','rate_v'}));
figure; loglog(hs,errors,'o-'); grid on; xlabel('Target mesh size'); ylabel('L^2 error');
legend('u_h','v_h','Location','best');
end
