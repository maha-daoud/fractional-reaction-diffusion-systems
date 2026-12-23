function mesh = disk_mesh(h,method)
% Construct the disk and an auxiliary annulus. Physical triangles come first.
if nargin<2, method='rings'; end
validateattributes(h,{'numeric'},{'scalar','real','finite','positive'});
R=1.1;
if strcmp(method,'pde')
    if exist('initmesh','file')==0
        error('PDE Toolbox required for this mesh method.')
    end
    [p,~,tt]=initmesh(@circleincircle,'hmax',h);
    t=[tt(1:3,tt(4,:)==2).';tt(1:3,tt(4,:)==1).'];
    nb=sum(tt(4,:)==2);
    nf=find(hypot(p(1,:),p(2,:))<1-1e-10).';
elseif strcmp(method,'rings')
    nr=max(2,ceil(1/h));
    p=[0;0];
    for j=1:nr
        r=j/nr;
        n=max(8,4*ceil(2*pi*r/(4*h)));
        theta=2*pi*(0:n-1)/n;
        if j==nr, boundary=size(p,2)+(1:n); end
        p=[p,r*[cos(theta);sin(theta)]]; %#ok<AGROW>
    end
    ninside=size(p,2);
    t=delaunay(p(1,:).',p(2,:).');
    nb=size(t,1);
    nf=(1:boundary(1)-1).';
    previous=boundary;
    nrout=max(1,ceil((R-1)/h));
    for j=1:nrout
        r=1+(R-1)*j/nrout;
        next=size(p,2)+(1:n);
        p=[p,r*[cos(theta);sin(theta)]]; %#ok<AGROW>
        k=[2:n,1];
        t=[t;previous(:),next(:),next(k).';previous(:),next(k).',previous(k).']; %#ok<AGROW>
        previous=next;
    end
    assert(ninside==boundary(end))
else
    error('Unknown mesh method.')
end
x=p(1,:); y=p(2,:);
X=x(t); Y=y(t);
area=0.5*((X(:,2)-X(:,1)).*(Y(:,3)-Y(:,1))-(X(:,3)-X(:,1)).*(Y(:,2)-Y(:,1)));
flip=area<0; t(flip,[2,3])=t(flip,[3,2]); area=abs(area);
assert(all(area>0) && nb>0 && ~isempty(nf),'Invalid triangulation.')
mesh=struct('p',p,'t',t,'R',R,'nb',nb,'nt',size(t,1),...
            'nn',size(p,2),'nf',nf,'area',area);
end
