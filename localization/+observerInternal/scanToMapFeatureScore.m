function [packet,evaluateFrozen]=scanToMapFeatureScore(fixed,moving,origin,radius,geometry,query,directional)
% Evaluate the calibrated score with a fixed crop and a moving query.
% The optional evaluator reuses the fixed class support and intrinsic weights.
    if nargin<5,geometry=false;end
    if nargin<6,query=origin;end
    if nargin<7,directional=false;end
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
    count=numel(names);
    maps=cell(count,1);scans=cell(count,1);
    shares=zeros(count,2);bounds=zeros(count,1);
    ideal=zeros(count,1);field=zeros(3,3,count);curvature=field;
    for k=1:count
        [maps{k},shares(k,1)]=classComponents(fixed,names(k));
        [scan,shares(k,2)]=classComponents(moving,names(k));
        [alpha,field(:,:,k),curvature(:,:,k),ideal(k),energy]=scanGeometry(scan,rho,directional || geometry);
        if directional && count>1
            % Field discrepancy plus log divergence bounds the class score.
            bounds(k)=ideal(k)+(fieldEnergy(maps{k})-energy)/(2*(rho+energy));
        end
        scan.weight=alpha;
        scans{k}=scan;
    end
    if directional && count>1
        % Keep shared mass before normalizing within each class.
        common=min(shares./sum(shares,1),[],2);
        relative=common/max(common);
        slope=relative./bounds;
        normalizer=sum(slope);
        % The ideal-map diagnostic uses the same mass ratios and B_c=J_c^0.
        idealWeights=relative./ideal;
        idealWeights=idealWeights/sum(idealWeights);
    else
        idealWeights=ones(count,1)/max(1,count);
    end
    evaluateFrozen=@atPose;
    packet=atPose(query);

    function result=atPose(pose)
        pose=reshape(pose,3,1);
        result=base;result.linearizationPose=pose;
        R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
        if geometry || directional,U=blkdiag(R,1);end
        if geometry
            result.fieldGram=zeros(3);result.alignedCurvature=zeros(3);
        end
        if count==0,return;end
        scores=zeros(count,1);
        for i=1:count
            [scores(i),ascent,precision,support]=directionalEvidence( ...
                maps{i},scans{i},R,pose(1:2)-origin(1:2),rho,directional);
            if geometry || directional,G=U*field(:,:,i)*U.';end
            if directional,precision=G+precision;end
            result.channels(i)=struct('name',names(i),'score',scores(i),'supportFraction',support, ...
                'gradient',-ascent,'gram',precision);
            if geometry
                result.fieldGram=result.fieldGram+idealWeights(i)*G;
                result.alignedCurvature=result.alignedCurvature+idealWeights(i)*U*curvature(:,:,i)*U.';
            end
        end
        if directional && count>1
            factors=(1-relative)+slope.*scores;
            result.score=prod(factors)/normalizer;
            % Use the product rule without dividing by a vanishing factor.
            coeff=slope/normalizer;
            for i=1:count
                coeff(i)=coeff(i)*prod(factors((1:count)~=i));
            end
        else
            coeff=ones(count,1)/count;
            result.score=mean(scores);
        end
        for i=1:count
            channel=result.channels(i);
            result.channels(i).coefficient=coeff(i);
            result.gradient=result.gradient+coeff(i)*channel.gradient;
            result.gram=result.gram+coeff(i)*channel.gram;
            result.similarity=result.similarity+coeff(i)*channel.supportFraction;
        end
        result.gram=(result.gram+result.gram.')/2;
        result.available=result.similarity>0;
        if result.available
            result.minimumGramEigenvalue=min(eig(result.gram));
        else
            result.gram=zeros(3);
        end
    end
end

function [c,mass]=classComponents(cloud,name)
    use=cloud.semanticName==name & cloud.mixtureWeight>0;
    w=cloud.mixtureWeight(use);
    mass=sum(w);
    c=struct('mu',cloud.mean(use,:),'cov',cloud.covariance(:,:,use),'weight',w/mass);
end

function [energy,values]=fieldEnergy(c)
    count=numel(c.weight);values=zeros(count,1);
    blockSize=max(1,floor(250000/count));
    for first=1:blockSize:count
        j=first:min(first+blockSize-1,count);
        density=gaussianPairs(c,c.mu(j,:),c.cov(:,:,j));
        values(j)=sum(density,1).';
    end
    energy=c.weight.'*values;
end

function [alpha,field,curvature,ideal,energy]=scanGeometry(scan,rho,needGram)
    if ~needGram
        [energy,selfDensity]=fieldEnergy(scan);
        alpha=scan.weight.*(rho+selfDensity);
        alpha=alpha/sum(alpha);
        field=zeros(3);curvature=field;ideal=0;
        return
    end
    % For each self pair differentiate log K with respect to the second
    % component. Its mean and covariance both rotate. The negative Hessian
    % of the summed linear overlap is the field Gram at alignment.
    n=numel(scan.weight);
    selfDensity=zeros(n,1);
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
        selfDensity(j)=sum(density,1).';
        w=density.*scan.weight(j).';
        field=field+[sum(w.*(xx-x.^2),'all'),sum(w.*(xy-x.*y),'all'),sum(w.*(px-x.*yaw),'all'); ...
            0,sum(w.*(yy-y.^2),'all'),sum(w.*(py-y.*yaw),'all'); ...
            0,0,-sum(w.*(yawSecond+yaw.^2),'all')];
        grad=[sum(density.*x,1);sum(density.*y,1);sum(density.*yaw,1)];
        support=support+(grad.*(scan.weight(j)./(rho+selfDensity(j))).')*grad.';
    end
    energy=scan.weight.'*selfDensity;
    Z=rho+energy;
    alpha=scan.weight.*(rho+selfDensity)/Z;
    ideal=log1p(selfDensity/rho).'*alpha;
    field=(field+triu(field,1).')/Z;
    [V,D]=eig(field,'vector');
    assert(min(D)>=-1e-9*max(1,max(D)),'VehicleLocalization:InvalidFieldGram', ...
        'The ideal field Gram lost positive semidefiniteness.');
    field=V*diag(max(D,0))*V.';
    curvature=field+(support+support.')/(2*Z);
end

function [score,g,H,mass]=directionalEvidence(reference,query,R,translation,rho,directional)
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
        weight=pairDensity./(rho+mapSupport);
        if ~directional,weight=weight.*query.weight(j).';end
        score=score+log1p(mapSupport/rho)*query.weight(j);
        lx=lever(j,1).';ly=lever(j,2).';
        da=-2*xy(j);db=xx(j)-yy(j);dd=2*xy(j);
        % Differentiate both the rotated center and its scatter matrix.
        shapeDerivative=da.*qx.^2+2*db.*qx.*qy+dd.*qy.^2;
        logDetDerivative=(d.*da-2*b.*db+a.*dd)./detS;
        yawDerivative=qx.*lx+qy.*ly+.5*shapeDerivative-.5*logDetDerivative;
        if directional
            % h_j is the full gradient of log(1+D_j), including shape.
            % Its second moment augments the rotated field Gram.
            h=[sum(weight.*qx,1);sum(weight.*qy,1);sum(weight.*yawDerivative,1)];
            g=g+h*query.weight(j);
            H=H+(h.*query.weight(j).')*h.';
            mass=mass+(mapSupport./(rho+mapSupport))*query.weight(j);
            continue
        end
        mass=mass+sum(weight,'all');
        g=g+[sum(weight.*qx,'all');sum(weight.*qy,'all');sum(weight.*yawDerivative,'all')];
        wx=weight.*d./detS;wxy=-weight.*b./detS;wy=weight.*a./detS;
        xc=wx.*lx+wxy.*ly;yc=wxy.*lx+wy.*ly;
        H=H+[sum(wx,'all'),sum(wxy,'all'),sum(xc,'all'); ...
            0,sum(wy,'all'),sum(yc,'all');0,0,sum(lx.*xc+ly.*yc,'all')];
    end
    if ~directional,H=H+triu(H,1).';end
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
