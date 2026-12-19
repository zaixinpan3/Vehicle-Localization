function heat=gaussianScaleSpace(fixed,moving,origin,radius,directional)
% Both fusion rules use the same centroid and axis proposals.
% All finite scales share the same crop and masses.
    if nargin<5,directional=false;end
    heat=struct('seed',origin,'axisSeed',origin,'widths',[],'evaluate',@atScale);
    if isempty(fixed) || isempty(moving),return;end
    names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    if isempty(names),return;end
    X=zeros(2,numel(names));Y=X;moment=0;precision=0;
    correlation=0;mass=0;
    for k=1:numel(names)
        [X(:,k),scanTensor,r,p]=moments(moving,names(k));
        [Y(:,k),mapTensor]=moments(fixed,names(k));
        correlation=correlation+mapTensor*conj(scanTensor);
        mass=mass+abs(mapTensor)*abs(scanTensor);
        moment=moment+r;precision=precision+p;
    end
    % Centering removes translation. Traceless planar covariance rotates
    % by twice the yaw, so choose the nearer of the two equivalent axes.
    if abs(correlation)>eps*mass
        phase=angle(correlation)-2*origin(3);
        heat.axisSeed(3)=origin(3)+atan2(sin(phase),cos(phase))/2;
    end
    x=mean(X,2);y=mean(Y,2);
    H=(X-x)*(Y-y).';
    z=[trace(H);H(1,2)-H(2,1)];
    yaw=origin(3);
    if norm(z)>eps*norm(X-x,'fro')*norm(Y-y,'fro')
        offset=atan2(z(2),z(1))-yaw;
        yaw=yaw+atan2(sin(offset),cos(offset));
    end
    R=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
    heat.seed=[origin(1:2)+y-R*x;yaw];
    spread=sqrt(max(0,moment/numel(names)-x.'*x));
    resolution=sqrt(numel(names)/precision);
    assert(resolution>0 && isfinite(resolution) && isfinite(spread), ...
        'VehicleLocalization:ScanResolution','Require finite spread and positive scan resolution.');
    levels=floor(log2(max(1,spread/resolution)));
    heat.widths=spread*2.^(-(1:levels));

    function [packet,evaluate]=atScale(width,pose)
        % Each covariance receives the same isotropic heat. Recalibrate
        % self-support at this width, starting from the original moments.
        m=fixed;s=moving;
        blur=width^2*eye(2);
        m.covariance=m.covariance+blur;
        s.covariance=s.covariance+blur;
        [packet,evaluate]=observerInternal.scanToMapFeatureScore(m,s,origin,radius,false,pose,directional);
    end
end

function [center,tensor,moment,precision]=moments(cloud,name)
    idx=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(idx);w=w(:)/sum(w);
    x=cloud.mean(idx,:);center=x.'*w;
    S=cloud.covariance(:,:,idx);
    a=S(1,1,:);b=S(1,2,:);d=S(2,2,:);
    z=(x-center.')*[1;1i];
    tensor=w.'*(z.^2+reshape(a-d+2i*b,[],1));
    if nargout>2
        moment=w.'*sum(x.^2,2);
        precision=w.'*reshape((a+d)./(2*(a.*d-b.^2)),[],1);
    end
end
