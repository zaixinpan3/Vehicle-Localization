function heat=gaussianScaleSpace(fixed,moving,origin,radius)
% Class centroids describe the broad-scale limit. Component shapes and
% relative displacements also supply native proposals for partial views.
    heat=struct('seed',origin,'axisSeed',origin,'axisPoses',zeros(3,0), ...
        'widths',[],'evaluate',@atScale);
    if isempty(fixed) || isempty(moving),return;end
    names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    count=numel(names);
    if count==0,return;end
    X=zeros(2,count);Y=X;weight=zeros(count,1);moment=0;precision=0;variance=0;
    correlation=zeros(2,1);mass=0;
    for k=1:count
        [X(:,k),scanTensor,v,weight(k),r,p]=moments(moving,names(k));
        [Y(:,k),mapTensor,u]=moments(fixed,names(k));
        correlation=correlation+weight(k)*[mapTensor.'*scanTensor; ...
            mapTensor(2)*scanTensor(1)-mapTensor(1)*scanTensor(2)];
        mass=mass+weight(k)*norm(mapTensor)*norm(scanTensor);
        variance=variance+weight(k)*(u+v);
        moment=moment+weight(k)*r;
        precision=precision+weight(k)*p;
    end
    w=weight/sum(weight);
    x=X*w;y=Y*w;
    H=((X-x).*w.')*(Y-y).';
    z=[trace(H);H(1,2)-H(2,1)];
    yaw=origin(3);
    if norm(z)>eps*norm(X-x,'fro')*norm(Y-y,'fro')
        offset=atan2(z(2),z(1))-yaw;
        yaw=yaw+atan2(sin(offset),cos(offset));
    end
    R=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
    heat.seed=[origin(1:2)+y-R*x;yaw];

    % The traceless within-component covariance rotates by twice the yaw.
    % Its two orientations have the same shape fit but different translations.
    if norm(correlation)>eps*mass
        phase=atan2(correlation(2),correlation(1))-2*origin(3);
        axisYaw=origin(3)+atan2(sin(phase),cos(phase))/2;
        heat.axisSeed(3)=axisYaw;
        widthM=sqrt(variance/(2*sum(weight)));
        R=[cos(axisYaw),-sin(axisYaw);sin(axisYaw),cos(axisYaw)];
        shifts=translationModes(fixed,moving,names,R,x,y,widthM);
        heat.axisPoses=[origin(1:2)+shifts;axisYaw,axisYaw+pi];
    end
    spread=sqrt(max(0,moment/sum(weight)-x.'*x));
    resolution=sqrt(sum(weight)/precision);
    assert(resolution>0 && isfinite(resolution) && isfinite(spread), ...
        'VehicleLocalization:ScanResolution','Require finite spread and positive scan resolution.');
    levels=floor(log2(max(1,spread/resolution)));
    heat.widths=spread*2.^(-(1:levels));

    function [packet,evaluate]=atScale(width,pose)
        % Recalibrate the scan at each width from its original moments.
        m=fixed;s=moving;
        blur=width^2*eye(2);
        m.covariance=m.covariance+blur;
        s.covariance=s.covariance+blur;
        [packet,evaluate]=observerInternal.scanToMapFeatureScore(m,s,origin,radius,false,pose);
    end
end

function [center,tensor,variance,mass,moment,precision]=moments(cloud,name)
    idx=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(idx);mass=sum(w);w=w(:)/mass;
    x=cloud.mean(idx,:);center=x.'*w;
    S=cloud.covariance(:,:,idx);
    a=reshape(S(1,1,:),1,[]);b=reshape(S(1,2,:),1,[]);d=reshape(S(2,2,:),1,[]);
    tensor=[a-d;2*b]*w;
    variance=(a+d)*w;
    if nargout>4
        moment=w.'*sum(x.^2,2);
        precision=((a+d)./(2*(a.*d-b.^2)))*w;
    end
end

function shifts=translationModes(fixed,moving,names,R,x,y,widthM)
    % Center the displacement lattice on its mean. Its pitch is the RMS
    % uncertainty of a pair along one axis. Average the votes in the modal
    % cell to recover a continuous translation for each orientation.
    pairs=cell(numel(names),1);weights=pairs;
    for k=1:numel(names)
        m=fixed.semanticName==names(k) & fixed.mixtureWeight>0;
        s=moving.semanticName==names(k) & moving.mixtureWeight>0;
        u=fixed.mixtureWeight(m);v=moving.mixtureWeight(s);
        weights{k}=reshape((u(:)/sum(u))*v(:).',[],1);
        map=(fixed.mean(m,:)-y.')*R;scan=moving.mean(s,:)-x.';
        pairs{k}=[reshape(map(:,1)-scan(:,1).',[],1),reshape(map(:,2)-scan(:,2).',[],1), ...
            reshape(map(:,1)+scan(:,1).',[],1),reshape(map(:,2)+scan(:,2).',[],1)];
    end
    d=vertcat(pairs{:});weight=vertcat(weights{:});
    shifts=y+R*[-x,x];
    for k=1:2
        votes=d(:,2*k-1:2*k);
        bin=round(votes/widthM);
        bin=bin-min(bin,[],1);
        id=1+bin(:,1)+(1+max(bin(:,1)))*bin(:,2);
        counts=accumarray(id,weight,[],@sum,0,true);
        [~,peak]=max(counts);
        use=id==peak;
        shifts(:,k)=shifts(:,k)+R*(votes(use,:).'*weight(use))/counts(peak);
    end
end
