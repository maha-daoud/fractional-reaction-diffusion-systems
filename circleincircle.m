function [x,y]=circleincircle(bs,s)
% Geometry callback for the optional MATLAB PDE Toolbox mesh.
a=[0,pi/2,pi,3*pi/2,0,-pi/2,-pi,-3*pi/2];
b=[pi/2,pi,3*pi/2,2*pi,-pi/2,-pi,-3*pi/2,-2*pi];
switch nargin
    case 0
        x=8;
    case 1
        table=[a;b;ones(1,8);zeros(1,4),2*ones(1,4)];
        x=table(:,bs);
    case 2
        if isscalar(bs), bs=bs+zeros(size(s)); end
        radius=ones(size(s)); radius(bs<=4)=1.1;
        x=radius.*cos(s); y=radius.*sin(s);
end
end
