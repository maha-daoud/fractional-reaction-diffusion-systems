function [w,Q]=triangle_rule(name)
% Columns of Q are barycentric coordinates. Weights sum to one.
switch name
    case 'degree2'
        Q=[2/3,1/6,1/6;1/6,2/3,1/6;1/6,1/6,2/3];
        w=ones(3,1)/3;
    case 'degree5'
        a=(6+sqrt(15))/21; b=(6-sqrt(15))/21;
        Q=[ones(3,1)/3, permute_pair(a), permute_pair(b)];
        w=[9/40;repmat((155+sqrt(15))/1200,3,1);...
            repmat((155-sqrt(15))/1200,3,1)];
    otherwise
        error('Unknown quadrature.')
end
end
function Q=permute_pair(a)
% The repeated barycentric coefficient is a.
c=1-2*a;
Q=[c,a,a;a,c,a;a,a,c];
end
