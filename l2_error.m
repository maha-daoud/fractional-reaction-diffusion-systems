function e=l2_error(mesh,U,exact)
[w,Q]=triangle_rule('degree5');
t=mesh.t(1:mesh.nb,:);
x=mesh.p(1,:); y=mesh.p(2,:);
E=U(t)*Q-exact(x(t)*Q,y(t)*Q);
e=sqrt(sum(mesh.area(1:mesh.nb).*((E.^2)*w)));
end
