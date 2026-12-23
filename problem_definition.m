function cfg=problem_definition(cfg)
% Rebuild function handles after changing s1, s2, d1, d2, beta, or example.
s1=cfg.s1; s2=cfg.s2; d1=cfg.d1; d2=cfg.d2; beta=cfg.beta;
phi1=@(x,y) max(0,1-x.^2-y.^2).^s1;
phi2=@(x,y) max(0,1-x.^2-y.^2).^s2;
c1=4^s1*gamma(1+s1)^2;
c2=4^s2*gamma(1+s2)^2;
cfg.uex=[]; cfg.vex=[];
switch cfg.example
    case 'polynomial'
        cfg.F=@(u,v) -u.*v.^beta;
        cfg.G=@(u,v)  u.*v.^beta;
        cfg.uex=@(t,x,y) exp(-t).*phi1(x,y);
        cfg.vex=@(t,x,y) 2*exp(-t).*phi2(x,y);
    case 'linear'
        cfg.F=@(u,v) -u+v;
        cfg.G=@(u,v)  u-v;
        cfg.uex=@(t,x,y) exp(-t).*phi1(x,y);
        cfg.vex=@(t,x,y) 2*exp(-t).*phi2(x,y);
    case 'exponential'
        cfg.F=@(u,v) -u.*exp(v.^beta);
        cfg.G=@(u,v)  u.*exp(v.^beta);
        cfg.u0=phi1; cfg.v0=@(x,y) 0.5*phi2(x,y);
        cfg.f=@(t,x,y) zeros(size(x));
        cfg.g=@(t,x,y) zeros(size(x));
        return
    case 'custom'
        % A simple mass-transfer reaction; replace all six handles here.
        cfg.F=@(u,v) -u.*v;
        cfg.G=@(u,v)  u.*v;
        cfg.u0=phi1; cfg.v0=@(x,y) 0.5*phi2(x,y);
        cfg.f=@(t,x,y) zeros(size(x));
        cfg.g=@(t,x,y) zeros(size(x));
        return
    otherwise
        error('Unknown example: %s',cfg.example)
end
uex=cfg.uex; vex=cfg.vex; F=cfg.F; G=cfg.G;
cfg.u0=@(x,y) uex(0,x,y);
cfg.v0=@(x,y) vex(0,x,y);
cfg.f=@(t,x,y) -uex(t,x,y)+d1*c1*exp(-t)-F(uex(t,x,y),vex(t,x,y));
cfg.g=@(t,x,y) -vex(t,x,y)+2*d2*c2*exp(-t)-G(uex(t,x,y),vex(t,x,y));
end
