function [packet,evaluateFrozen]=scanToMapFeatureScore(fixed,moving,origin,radius,geometry,query)
% Evaluate the calibrated score with a fixed crop and a moving query.
% The optional evaluator reuses the fixed class support and intrinsic weights.
    if nargin<5,geometry=false;end
    if nargin<6,query=origin;end
    base=struct('linearizationPose',origin,'gradient',zeros(3,1),'gram',zeros(3), ...
        'score',0,'similarity',0,'available',false,'minimumGramEigenvalue',NaN, ...
        'mapComponents',0,'sourceComponents',0,'sharedClasses',strings(1,0), ...
        'channels',struct('name',{},'score',{},'supportFraction',{},'gradient',{},'gram',{}));
    rho=1/(pi*radius^2);
    names=strings(1,0);
    if ~isempty(fixed)
        names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
        base.mapComponents=fixed.numComponents;
        base.sourceComponents=moving.numComponents;
        base.sharedClasses=reshape(string(names),1,[]);
    end
    maps=cell(numel(names),1);scans=cell(numel(names),1);
    field=zeros(3);curvature=zeros(3);
    for classIndex=1:numel(names)
        maps{classIndex}=classComponents(fixed,names(classIndex));
        scan=classComponents(moving,names(classIndex));
        [alpha,selfDensity]=calibratedWeights(scan,rho);
        if geometry
            [G,K]=alignedGeometry(scan,rho,selfDensity);
            field=field+G/numel(names);
            curvature=curvature+K/numel(names);
        end
        scan.weight=alpha;
        scans{classIndex}=scan;
    end
    evaluateFrozen=@atPose;
    packet=atPose(query);

    function result=atPose(pose)
        pose=reshape(pose,3,1);
        result=base;result.linearizationPose=pose;
        R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
        if geometry
            U=blkdiag(R,1);
            result.fieldGram=U*field*U.';
            result.alignedCurvature=U*curvature*U.';
        end
        for k=1:numel(names)
            [score,ascent,precision,support]=directionalEvidence(maps{k},scans{k},R,pose(1:2)-origin(1:2),rho);
            channel=struct('name',names(k),'score',score,'supportFraction',support,'gradient',-ascent,'gram',precision);
            result.channels(k)=channel;
            result.gradient=result.gradient+channel.gradient/numel(names);
            result.gram=result.gram+precision/numel(names);
            result.score=result.score+score/numel(names);
            result.similarity=result.similarity+support/numel(names);
        end
        result.gram=(result.gram+result.gram.')/2;
        result.available=result.similarity>0;
        if result.available,result.minimumGramEigenvalue=min(eig(result.gram));end
    end
end

function c=classComponents(cloud,name)
    use=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(use);
    c=struct('mu',cloud.mean(use,:),'cov',cloud.covariance(:,:,use),'weight',w/sum(w));
end

function [alpha,selfDensity]=calibratedWeights(scan,rho)
    % Use physical densities: rho + selfDensity is rho times (1 + S_j).
    count=numel(scan.weight);
    selfDensity=zeros(count,1);
    blockSize=max(1,floor(250000/count));
    for first=1:blockSize:count
        j=first:min(first+blockSize-1,count);
        density=gaussianPairs(scan,scan.mu(j,:),scan.cov(:,:,j));
        selfDensity(j)=sum(density,1).';
    end
    alpha=scan.weight.*(rho+selfDensity);
    alpha=alpha/sum(alpha);
end

function [field,curvature]=alignedGeometry(scan,rho,selfDensity)
    % For each self pair differentiate log K with respect to the second
    % component. Its mean and covariance both rotate. The negative Hessian
    % of the summed linear overlap is the field Gram at alignment.
    n=numel(scan.weight);
    Z=rho+scan.weight.'*selfDensity;
    field=zeros(3);support=zeros(3);
    chunk=max(1,floor(100000/n));
    for first=1:chunk:n
        j=first:min(n,first+chunk-1);
        mu=scan.mu(j,:);S=scan.cov(:,:,j);
        [density,x,y,a,b,d,detS]=gaussianPairs(scan,mu,S);
        xx=d./detS;xy=-b./detS;yy=a./detS;
        % S'=[u,v;v,-u] and S''=[-2v,2u;2u,2v].
        u=-2*reshape(S(1,2,:),1,[]);
        v=reshape(S(1,1,:)-S(2,2,:),1,[]);
        mx=mu(:,1).';my=mu(:,2).';
        trace1=(xx-yy).*u+2*xy.*v;
        yaw=-my.*x+mx.*y+.5*(u.*(x.^2-y.^2)+2*v.*x.*y-trace1);
        dx=-my+u.*x+v.*y;dy=mx+v.*x-u.*y;
        px=xx.*dx+xy.*dy;py=xy.*dx+yy.*dy;
        trace2=trace1.^2+2*(u.^2+v.^2)./detS;
        yawSecond=-mx.*x-my.*y-dx.*px-dy.*py+trace2/2 ...
            -v.*(x.^2-y.^2-xx+yy)+2*u.*(x.*y-xy);
        w=density.*scan.weight(j).'/Z;
        field=field+[sum(w.*(xx-x.^2),'all'),sum(w.*(xy-x.*y),'all'),sum(w.*(px-x.*yaw),'all'); ...
            0,sum(w.*(yy-y.^2),'all'),sum(w.*(py-y.*yaw),'all'); ...
            0,0,-sum(w.*(yawSecond+yaw.^2),'all')];
        grad=[sum(density.*x,1);sum(density.*y,1);sum(density.*yaw,1)];
        support=support+(grad.*(scan.weight(j)./(rho+selfDensity(j))).')*grad.'/Z;
    end
    field=field+triu(field,1).';
    [V,D]=eig(field,'vector');
    assert(min(D)>=-1e-9*max(1,max(D)),'VehicleLocalization:InvalidFieldGram', ...
        'The ideal field Gram lost positive semidefiniteness.');
    field=V*diag(max(D,0))*V.';
    curvature=field+(support+support.')/2;
end

function [score,g,H,mass]=directionalEvidence(reference,query,R,translation,rho)
    rotatedCenter=query.mu*R.';
    lever=[-rotatedCenter(:,2),rotatedCenter(:,1)];
    center=rotatedCenter+translation.';
    rotated=pagemtimes(pagemtimes(R,query.cov),R.');
    xx=reshape(rotated(1,1,:),1,[]);
    xy=reshape(rotated(1,2,:),1,[]);
    yy=reshape(rotated(2,2,:),1,[]);
    H=zeros(3);g=zeros(3,1);score=0;mass=0;
    % Each column needs every same-class partner for its mixture density.
    % Block only the query components to bound temporary pair-array size.
    blockSize=max(1,floor(250000/size(reference.mu,1)));
    for start=1:blockSize:size(query.mu,1)
        j=start:min(start+blockSize-1,size(query.mu,1));
        [pairDensity,qx,qy,a,b,d,detS]=gaussianPairs(reference,center(j,:),rotated(:,:,j));
        mapSupport=sum(pairDensity,1);
        % The pair coefficients for query j sum to its calibrated mass times
        % its own support fraction, including when several map features overlap.
        weight=pairDensity./(rho+mapSupport).*query.weight(j).';
        score=score+log1p(mapSupport/rho)*query.weight(j);
        mass=mass+sum(weight,'all');
        lx=lever(j,1).';ly=lever(j,2).';
        da=-2*xy(j);db=xx(j)-yy(j);dd=2*xy(j);
        % Differentiate both the rotated center and its scatter matrix.
        shapeDerivative=da.*qx.^2+2*db.*qx.*qy+dd.*qy.^2;
        logDetDerivative=(d.*da-2*b.*db+a.*dd)./detS;
        yawDerivative=qx.*lx+qy.*ly+.5*shapeDerivative-.5*logDetDerivative;
        g=g+[sum(weight.*qx,'all');sum(weight.*qy,'all');sum(weight.*yawDerivative,'all')];
        wx=weight.*d./detS;wxy=-weight.*b./detS;wy=weight.*a./detS;
        xc=wx.*lx+wxy.*ly;yc=wxy.*lx+wy.*ly;
        H=H+[sum(wx,'all'),sum(wxy,'all'),sum(xc,'all'); ...
            0,sum(wy,'all'),sum(yc,'all');0,0,sum(lx.*xc+ly.*yc,'all')];
    end
    H=H+triu(H,1).';
end

function [density,qx,qy,a,b,d,detS]=gaussianPairs(reference,center,covariance)
    a=reshape(reference.cov(1,1,:),[],1)+reshape(covariance(1,1,:),1,[]);
    b=reshape(reference.cov(1,2,:),[],1)+reshape(covariance(1,2,:),1,[]);
    d=reshape(reference.cov(2,2,:),[],1)+reshape(covariance(2,2,:),1,[]);
    detS=a.*d-b.^2;
    dx=reference.mu(:,1)-center(:,1).';
    dy=reference.mu(:,2)-center(:,2).';
    qx=(d.*dx-b.*dy)./detS;
    qy=(a.*dy-b.*dx)./detS;
    density=reference.weight.*exp(-0.5*max(0,dx.*qx+dy.*qy))./(2*pi*sqrt(detS));
end
