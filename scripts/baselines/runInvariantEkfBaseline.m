function estimate=runInvariantEkfBaseline(data,lateral,cfg,options)
% Same intrinsic state/predictor and four additional outputs, with covariance feedback.
% LiDAR is a local quadratic overlap likelihood, not a Gaussian pose sensor.
% Its temperature is a tunable empirical likelihood scale.
    arguments
        data struct
        lateral struct
        cfg struct
        options.LidarTemperature double=1
        options.ProcessScale double=1
        options.Iterations double=1
        options.PoseProvider=[]
    end
    h=data.highRate;t=h.time;n=numel(t);
    x=cfg.initialState(:);if numel(x)==7,x(8)=0;end
    velocityValid=lateral.velocityValid(:);
    if isfield(h,'bodyVelocityValid'),velocityValid=velocityValid & h.bodyVelocityValid(:);end
    accelerationValid=true(n,1);
    if isfield(h,'bodyAccelerationValid'),accelerationValid=h.bodyAccelerationValid(:);end
    P=diag([.5,.5,1,.5,.5,1,deg2rad(2),.02].^2);Z=nan(n,8);seconds=zeros(n,1);
    G=zeros(3,8);G(:,[1,4,7])=eye(3);
    % Nominal process and sensor scales of the comparison filter.
    noise=struct('jerkMps3',.05,'velocityMps',.256,'accelerationMps2',.233);
    R=diag([noise.velocityMps^2*[1,1],noise.accelerationMps2^2*[1,1]]);
    receiver=jsondecode(fileread(which('mncavGnssHeading.json')));
    heading=localizationSupport.headingMeasurements(data,t,cfg);
    for k=1:n
        timer=tic;dt=0;if k>1,dt=t(k)-t(k-1);end
        old=x;x=localizationSupport.predict(old,dt,cfg);
        F=zeros(8);for j=1:8,d=1e-5*max(1,abs(old(j)));a=old;a(j)=a(j)+d;b=old;b(j)=b(j)-d;F(:,j)=(localizationSupport.predict(a,dt,cfg)-localizationSupport.predict(b,dt,cfg))/(2*d);end
        Q=diag([1e-6,1e-4,noise.jerkMps3^2,1e-6,1e-4,noise.jerkMps3^2,1e-7,.03^2]);
        P=F*P*F.'+options.ProcessScale*dt*Q;
        antennaYaw=x(7);
        if heading.valid(k)
            antennaYaw=heading.heading(k);
            delta=antennaYaw-x(7);
            [x,P]=update(x,P,atan2(sin(delta),cos(delta)),G(3,:),receiver.headingErrorScaleRad^2);
        end
        if isfield(data,'gnss') && data.gnss.valid(k)
            [z,I]=localizationSupport.correctGnssOutputPoint(data.gnss.position(k,:),data.gnss.information(:,:,k),antennaYaw,cfg.gnss.outputPoint);
            H=zeros(2,8);H(:,[1,4])=eye(2);[x,P]=update(x,P,z.'-H*x,H,I\eye(2));
        end
        vy=NaN;
        if velocityValid(k),vy=lateral.lateralVelocity(k);end
        packet=localizationSupport.measurements(h.longitudinalSpeed(k),vy, ...
            h.longitudinalAcceleration(k),h.lateralAcceleration(k),velocityValid(k),accelerationValid(k),cfg);
        active=packet.valid;
        if any(active)
            [predicted,H]=localizationSupport.outputs(x,cfg);
            [x,P]=update(x,P,packet.value(active)-predicted(active),H(active,:),R(active,active));
        end
        if ~isempty(options.PoseProvider) && dt>0
            measurement=options.PoseProvider(k,x([1,4,7]));
            if ~isempty(measurement)
                U=measurement.basis;residual=measurement.pose-x([1,4,7]);residual(3)=atan2(sin(residual(3)),cos(residual(3)));
                [x,P]=update(x,P,U.'*residual,U.'*G,U.'*measurement.covariance*U);
            end
        elseif isfield(data,'lidarOverlap') && data.lidarOverlap.valid(k) && dt>0
            prior=x;Pi=P\eye(8);current=x;measurement=[];
            for it=1:options.Iterations
                measurement=evaluateRegistrationOverlap(data.lidarOverlap.map,data.lidarOverlap.sources{k},current([1,4,7]),data.lidarOverlap.config);
                if ~measurement.available,break;end
                Hq=measurement.pairPrecision/options.LidarTemperature;g=measurement.gradient/options.LidarTemperature;
                next=current-(Pi+G.'*Hq*G)\(Pi*(current-prior)+G.'*g);
                % Bound iteration size, preserving local tracking initialization.
                delta=next-current;ratio=max([1,norm(delta([1,4]))/1,abs(delta(7))/.1]);next=current+delta/ratio;
                if norm(next-current)<1e-6,current=next;break;end
                current=next;
            end
            if ~isempty(measurement) && measurement.available,x=current;P=(Pi+G.'*Hq*G)\eye(8);end
        end
        P=(P+P.')/2;Z(k,:)=x.';seconds(k)=toc(timer);
        if any(~isfinite(x)) || norm(x([2,5]))>100,break;end
    end
    estimate=struct('pose',Z(:,[1,4,7]),'z',Z,'seconds',seconds);
end
function [x,P]=update(x,P,r,H,R)
    K=(P*H.')/(H*P*H.'+R);x=x+K*r;A=eye(8)-K*H;P=A*P*A.'+K*R*K.';
end

function measurement=evaluateRegistrationOverlap(fixedCloud,movingCloud,pose,cfg)
% Registration EKF quadratic model in physical pose coordinates.
    arguments
        fixedCloud (1,1) struct
        movingCloud (1,1) struct
        pose (3,1) double {mustBeReal,mustBeFinite}
        cfg (1,1) struct = overlapGradientConfig()
    end
    measurement=struct('available',false,'gradient',zeros(3,1),'pairPrecision',zeros(3));
    [fixed,moving]=localizationSupport.prepareLocalFeatures(fixedCloud,movingCloud,pose,cfg);
    if isempty(fixed),return;end
    classes=intersect(fixed.semanticName(fixed.mixtureWeight>0),moving.semanticName(moving.mixtureWeight>0));
    count=0;
    for name=classes(:).'
        f=overlapClassComponents(fixed,name);
        m=overlapClassComponents(moving,name);
        [energy,ascent,precision]=registrationPairs(f,m,[0,0,pose(3)]);
        if energy<=realmin,continue;end
        measurement.gradient=measurement.gradient-ascent(:)/energy;
        measurement.pairPrecision=measurement.pairPrecision+precision;
        measurement.available=true;
        count=count+1;
    end
    if count>0
        measurement.gradient=measurement.gradient/count;
        measurement.pairPrecision=(measurement.pairPrecision+measurement.pairPrecision.')/(2*count);
    end
end

function part=overlapClassComponents(components,name)
% Keep the fields used by the overlap integral for one feature channel.
    keep=components.semanticName==name & components.mixtureWeight>0;
    part=struct('mean',components.mean(keep,:), 'covariance',components.covariance(:,:,keep), ...
        'mixtureWeight',components.mixtureWeight(keep), 'semanticName',components.semanticName(keep));
end

function [energy,gradient,metric]=registrationPairs(fixed,moving,pose)
% The per-class scale cancels in the EKF log gradient and normalized precision.
    c = cos(pose(3)); s = sin(pose(3));
    rotation = [c -s; s c];
    means = moving.mean*rotation.' + pose(1:2);
    meanDerivative = moving.mean*[-s -c; c -s].';
    a0 = reshape(moving.covariance(1,1,:), [], 1);
    b0 = reshape(moving.covariance(1,2,:), [], 1);
    d0 = reshape(moving.covariance(2,2,:), [], 1);
    ma = c*c*a0 - 2*c*s*b0 + s*s*d0;
    mb = c*s*(a0-d0) + (c*c-s*s)*b0;
    md = s*s*a0 + 2*c*s*b0 + c*c*d0;
    energy = 0; gradient = zeros(1,3); metric = zeros(3);
    fixedActive = fixed.mixtureWeight > 0;
    movingActive = moving.mixtureWeight > 0;
    names = intersect(unique(fixed.semanticName(fixedActive)), unique(moving.semanticName(movingActive)));
    for name = names.'
        f = find(fixed.semanticName == name & fixedActive);
        allMoving = find(moving.semanticName == name & movingActive);
        fa = reshape(fixed.covariance(1,1,f), [], 1);
        fb = reshape(fixed.covariance(1,2,f), [], 1);
        fd = reshape(fixed.covariance(2,2,f), [], 1);
        % Bound temporary pair arrays for large offline maps.
        blockSize = max(1, floor(250000/max(numel(f),1)));
        for start = 1:blockSize:numel(allMoving)
            m = allMoving(start:min(start+blockSize-1,end));
            a = fa + ma(m).'; b = fb + mb(m).'; d = fd + md(m).';
            determinant = a.*d - b.*b;
            dx = fixed.mean(f,1) - means(m,1).';
            dy = fixed.mean(f,2) - means(m,2).';
            qx = (d.*dx-b.*dy)./determinant;
            qy = (a.*dy-b.*dx)./determinant;
            kernel = exp(-0.5*(dx.*qx+dy.*qy))./(2*pi*sqrt(determinant));
            weighted = kernel.*(fixed.mixtureWeight(f)*moving.mixtureWeight(m).');
            energy = energy + sum(weighted,'all');
            if nargout > 1
                da = -2*mb(m).'; db = (ma(m)-md(m)).'; dd = 2*mb(m).';
                rotationTerm = qx.*meanDerivative(m,1).' + qy.*meanDerivative(m,2).' + ...
                    0.5*(qx.^2.*da+2*qx.*qy.*db+qy.^2.*dd - ...
                    (d.*da+a.*dd-2*b.*db)./determinant);
                gradient = gradient + [sum(weighted.*qx,'all'), sum(weighted.*qy,'all'), ...
                    sum(weighted.*rotationTerm,'all')];
            end
            if nargout > 2
                lx = meanDerivative(m,1).'; ly = meanDerivative(m,2).';
                sx = (d.*lx-b.*ly)./determinant; sy = (a.*ly-b.*lx)./determinant;
                metric = metric + [sum(weighted.*d./determinant,'all'), -sum(weighted.*b./determinant,'all'), sum(weighted.*sx,'all'); ...
                    0, sum(weighted.*a./determinant,'all'), sum(weighted.*sy,'all'); ...
                    0, 0, sum(weighted.*(lx.*sx+ly.*sy),'all')];
            end
        end
    end
    if nargout > 2
        metric = metric + triu(metric,1).';
        if energy > 0, metric = metric/energy; end
    end
end
