function packet=scanToMapFeatureScore(fixed,moving,pose,radius)
% Score each observed scan component against its same-class map mixture.
% gradient is the derivative of the negative score at fixed prepared features.
% gram is a PSD center-precision model for the sampled update.
    packet=struct('linearizationPose',pose,'gradient',zeros(3,1),'gram',zeros(3), ...
        'score',0,'similarity',0,'available',false,'minimumGramEigenvalue',NaN, ...
        'mapComponents',0,'sourceComponents',0,'sharedClasses',strings(1,0), ...
        'channels',struct('name',{},'score',{},'supportFraction',{},'gradient',{},'gram',{}));
    if isempty(fixed)
        return
    end
    packet.mapComponents=fixed.numComponents;
    packet.sourceComponents=moving.numComponents;
    names=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    packet.sharedClasses=reshape(string(names),1,[]);
    R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
    background=1/(pi*radius^2);
    for k=1:numel(names)
        mapClass=classComponents(fixed,names(k));
        scanClass=classComponents(moving,names(k));
        [score,ascent,precision,support]=directionalEvidence(mapClass,scanClass,R,background);
        c=struct('name',names(k),'score',score,'supportFraction',support, ...
            'gradient',-ascent,'gram',precision);
        packet.channels(k)=c;
        packet.gradient=packet.gradient+c.gradient/numel(names);
        packet.gram=packet.gram+c.gram/numel(names);
        packet.score=packet.score+c.score/numel(names);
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

function [score,g,H,mass]=directionalEvidence(reference,query,R,rho)
    center=query.mu*R.';
    lever=[-center(:,2),center(:,1)];
    rotated=pagemtimes(pagemtimes(R,query.cov),R.');
    xx=reshape(rotated(1,1,:),1,[]);
    xy=reshape(rotated(1,2,:),1,[]);
    yy=reshape(rotated(2,2,:),1,[]);
    fxx=reshape(reference.cov(1,1,:),[],1);
    fxy=reshape(reference.cov(1,2,:),[],1);
    fyy=reshape(reference.cov(2,2,:),[],1);
    H=zeros(3);g=zeros(3,1);score=0;mass=0;
    % Each column needs every same-class partner for its mixture density.
    % Block only the query components to bound temporary pair-array size.
    blockSize=max(1,floor(250000/size(reference.mu,1)));
    for start=1:blockSize:size(query.mu,1)
        j=start:min(start+blockSize-1,size(query.mu,1));
        a=fxx+xx(j);
        b=fxy+xy(j);
        d=fyy+yy(j);
        detS=a.*d-b.^2;
        dx=reference.mu(:,1)-center(j,1).';
        dy=reference.mu(:,2)-center(j,2).';
        qx=(d.*dx-b.*dy)./detS;
        qy=(a.*dy-b.*dx)./detS;
        squaredDistance=max(0,dx.*qx+dy.*qy);
        pairDensity=reference.weight.*exp(-0.5*squaredDistance)./(2*pi*sqrt(detS));
        mapSupport=sum(pairDensity,1);
        % The pair coefficients for query j sum to its scan mass times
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
