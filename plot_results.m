function plot_results(sol,cfg)
% Final surfaces and infinity-norm history.
mesh=sol.mesh; t=mesh.t(1:mesh.nb,:);
fig=figure('Color','w');
subplot(1,2,1); trisurf(t,mesh.p(1,:),mesh.p(2,:),sol.U(:,end));
axis tight; xlabel('x'); ylabel('y'); zlabel('u_h');
title(sprintf('u_h, t = %.3g',sol.time(end))); view(40,30); shading interp; colorbar
subplot(1,2,2); trisurf(t,mesh.p(1,:),mesh.p(2,:),sol.V(:,end));
axis tight; xlabel('x'); ylabel('y'); zlabel('v_h');
title(sprintf('v_h, t = %.3g',sol.time(end))); view(40,30); shading interp; colorbar
fig2=figure('Color','w');
plot(sol.history(:,1),sol.history(:,2:3),'LineWidth',1.5);
xlabel('Time'); ylabel('Discrete L^\infty norm'); legend('u_h','v_h','Location','best'); grid on
if cfg.store_results
    print(fig,fullfile(cfg.output_dir,'final_surfaces.png'),'-dpng','-r200');
    print(fig2,fullfile(cfg.output_dir,'norm_history.png'),'-dpng','-r200');
end
end
