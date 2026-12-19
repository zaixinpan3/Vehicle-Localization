function heat=gaussianScaleSpace(fixed,moving,origin,radius)
% Construct the centroid and axis proposals for endpoint selection.
% All finite scales share the same crop and masses.
    heat=struct('seed',origin,'axisSeed',origin,'widths',[],'evaluate',@atScale);
    if isempty(fixed) || isempty(moving),return;end
    names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    if isempty(names),return;end
    X=zeros(2,numel(names));Y=X;moment=0;precision=0;
    correlation=zeros(2,1);mass=0;
    for k=1:numel(names)
        [X(:,k),scanTensor,r,p]=moments(moving,names(k));
        [Y(:,k),mapTensor]=moments(fixed,names(k));
        correlation=correlation+[mapTensor.'*scanTensor; ...
            mapTensor(2)*scanTensor(1)-mapTensor(1)*scanTensor(2)];
        mass=mass+norm(mapTensor)*norm(scanTensor);
        moment=moment+r;precision=precision+p;
    end
    % Centering removes translation. Traceless planar covariance rotates
    % by twice the yaw, so choose the nearer of the two equivalent axes.
    if norm(correlation)>eps*mass
        phase=atan2(correlation(2),correlation(1))-2*origin(3);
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
        [packet,evaluate]=observerInternal.scanToMapFeatureScore(m,s,origin,radius,false,pose);
    end
end

function [center,tensor,moment,precision]=moments(cloud,name)
    idx=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(idx);w=w(:)/sum(w);
    x=cloud.mean(idx,:);center=x.'*w;
    S=cloud.covariance(:,:,idx);
    a=S(1,1,:);b=S(1,2,:);d=S(2,2,:);
    centered=x-center.';
    tensor=[centered(:,1).^2-centered(:,2).^2+reshape(a-d,[],1), ...
        2*(centered(:,1).*centered(:,2)+b(:))].'*w;
    if nargout>2
        moment=w.'*sum(x.^2,2);
        precision=w.'*reshape((a+d)./(2*(a.*d-b.^2)),[],1);
    end
end
