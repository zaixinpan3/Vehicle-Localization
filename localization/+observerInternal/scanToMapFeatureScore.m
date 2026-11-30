function packet=scanToMapFeatureScore(fixed,moving,pose)
% Score each observed scan component against its same-class map mixture.
% gradient is the derivative of the negative score at fixed prepared features.
% gram is a PSD center-precision model for the sampled update.
    packet=struct('linearizationPose',pose,'gradient',zeros(3,1),'gram',zeros(3), ...
        'logEvidence',0,'similarity',0,'available',false,'minimumGramEigenvalue',NaN, ...
        'mapComponents',0,'sourceComponents',0,'sharedClasses',strings(1,0), ...
        'channels',struct('name',{},'logEvidence',{},'supportFraction',{},'gradient',{},'gram',{}));
    if isempty(fixed)
        return
    end
    packet.mapComponents=fixed.numComponents;
    packet.sourceComponents=moving.numComponents;
    names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    packet.sharedClasses=reshape(string(names),1,[]);
    R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
    for k=1:numel(names)
        mapClass=classComponents(fixed,names(k));
        scanClass=classComponents(moving,names(k));
        [scanWeights,selfDensity]=selfSupportWeights(scanClass);
        [score,ascent,precision,support]=directionalEvidence(mapClass,scanClass,R,selfDensity,scanWeights);
        c=struct('name',names(k),'logEvidence',score,'supportFraction',support, ...
            'gradient',-ascent,'gram',precision);
        packet.channels(k)=c;
        packet.gradient=packet.gradient+c.gradient/numel(names);
        packet.gram=packet.gram+c.gram/numel(names);
        packet.logEvidence=packet.logEvidence+c.logEvidence/numel(names);
        packet.similarity=packet.similarity+c.supportFraction/numel(names);
    end
    packet.gram=(packet.gram+packet.gram.')/2;
    packet.available=packet.similarity>0;
    if packet.available,packet.minimumGramEigenvalue=min(eig(packet.gram));end
end

function c=classComponents(cloud,name)
    use=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(use);
    c=struct('mu',cloud.mean(use,:),'cov',cloud.covariance(:,:,use),'weight',w/sum(w));
end

function [weights,selfDensity]=selfSupportWeights(scan)
    % Use the original class masses for all within-scan overlaps.
    count=numel(scan.weight);
    selfDensity=zeros(count,1);
    blockSize=max(1,floor(250000/count));
    for start=1:blockSize:count
        j=start:min(start+blockSize-1,count);
        pairs=gaussianPairs(scan,scan.mu(j,:),scan.cov(:,:,j));
        selfDensity(j)=sum(pairs,1).';
    end
    weights=scan.weight.*selfDensity;
    weights=weights/sum(weights);
end

function [density,qx,qy,a,b,d,detS]=gaussianPairs(reference,center,covariance)
    % Rows are reference components, columns are the transported query block.
    a=reshape(reference.cov(1,1,:),[],1)+reshape(covariance(1,1,:),1,[]);
    b=reshape(reference.cov(1,2,:),[],1)+reshape(covariance(1,2,:),1,[]);
    d=reshape(reference.cov(2,2,:),[],1)+reshape(covariance(2,2,:),1,[]);
    detS=a.*d-b.^2;
    dx=reference.mu(:,1)-center(:,1).';
    dy=reference.mu(:,2)-center(:,2).';
    qx=(d.*dx-b.*dy)./detS;
    qy=(a.*dy-b.*dx)./detS;
    squaredDistance=max(0,dx.*qx+dy.*qy);
    density=reference.weight.*exp(-0.5*squaredDistance)./(2*pi*sqrt(detS));
end

function [score,g,H,mass]=directionalEvidence(reference,query,R,selfDensity,scanWeights)
    center=query.mu*R.';
    lever=[-center(:,2),center(:,1)];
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
        total=sum(pairDensity,1);
        weight=pairDensity./(selfDensity(j).'+total).*scanWeights(j).';
        score=score+log1p(total./selfDensity(j).')*scanWeights(j);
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
