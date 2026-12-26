classdef localizationSupport
% localizationSupport Shared implementation for the current localization pipeline.
% Static methods are grouped by responsibility below. File-local helpers use
% group-specific names to preserve the original lexical scopes.
% The public runtime entry remains runFullLocalizationObserver.
    methods (Static)

        %% Alignment and measurement support
        function [design,cfg]=designFullObserverGains(cfg)
        % Solve missing temporary gains, then verify before discretization.
            arguments
                cfg (1,1) struct=mncavFullObserverConfig()
            end
            assert(isfield(cfg,'iss'),'VehicleLocalization:MissingFullIssDomain','Declare the current continuous design domain.');
            if ~isfield(cfg,'invariantDesign')
                [~,cfg]=synthesizeMncavInvariantDesign(cfg);
            end
            design=localizationSupport.runtime(cfg);
        end

        function [aligned,lateral,metadata]=synchronizeLocalizationInputs(data,lateralInput,cfg)
        % synchronizeLocalizationInputs Align existing observations on LiDAR frames.
        % Offline bracket interpolation uses real endpoints only, without motion
        % extrapolation. Invalid endpoints or excessive gaps withdraw that channel.
        % The future-endpoint wait is reported separately from perception delay.
            arguments
                data (1,1) struct
                lateralInput (1,1) struct
                cfg (1,1) struct=mncavFullObserverConfig()
            end
            localizationSupport.rejectExternalLidar(data);
            assert(isfield(data,'lidarOverlap'),'VehicleLocalization:MissingOverlapSource', ...
                'Provide the scan clock and source clouds in lidarOverlap.');
            [aligned,lateral,metadata,selected]=observerInternal.alignFrameClock(data,lateralInput,cfg,data.lidarOverlap.time(:));
            aligned.lidarOverlap=data.lidarOverlap;aligned.lidarOverlap.time=aligned.highRate.time;
            aligned.lidarOverlap.sources=data.lidarOverlap.sources(selected);
            if isfield(data.lidarOverlap,'valid'),aligned.lidarOverlap.valid=data.lidarOverlap.valid(selected);end
        end

        function rejectExternalLidar(data)
            if isfield(data,'lidar')
                assert(~isfield(data,'lidarOverlap'),'VehicleLocalization:AmbiguousLidarInput', ...
                    'Supply only the map and scan clouds in lidarOverlap.');
                error('VehicleLocalization:ExternalLidarPose','Provide a map and scan clouds for LiDAR feedback.');
            end
            if isfield(data,'lidarOverlap')
                assert(~any(isfield(data.lidarOverlap,{'pose','evaluateResidual','evaluateGradient','gradient','residual'})), ...
                    'VehicleLocalization:ExternalLidarPose','Provide feature clouds for LiDAR feedback.');
            end
        end

        function support=lidarPoseSupport(gram,cfg)
        % lidarPoseSupport Local normalized pose support of admitted LiDAR alone.
        % Inspect the sampled LiDAR metric or a supplied residual Gram.
        % A positive yaw diagonal can constrain only a position/yaw combination.
        % Project a PSD factor's yaw column off its translation column space to
        % measure heading after free translation, without Schur subtraction.
        % Normalize nonzero translation columns before SVD: even a tiny column
        % may absorb yaw when translation is free. These are local geometric
        % diagnostics; neither source freshness nor correct alignment is tested.
        % Strengths above 1e-10 count as numerical support. precisionMeetsFloor also
        % tests the supplied matrix against the design floor, independently of
        % the score-Hessian sector required by the ISS proof.
            arguments
                gram (1,1) struct
                cfg (1,1) struct
            end
            kept=4-gram.rank:3;
            strengths=gram.eigenvalues(kept);threshold=1e-10;
            active=strengths>threshold;dimension=nnz(active);
            B=diag(sqrt(strengths(active)))*gram.eigenvectors(:,kept(active)).';
            admitted=B.'*B;
            minimumStrength=0;
            if dimension==3,minimumStrength=min(strengths);end
            position=B(:,1:2);heading=B(:,3);
            columnNorm=vecnorm(position,2,1);nonzero=columnNorm>0;
            if any(nonzero)
                position=position(:,nonzero)./columnNorm(nonzero);
                [Q,values,~]=svd(position,'econ','vector');
                Q=Q(:,values>max(size(position))*eps(max(values)));
                if size(Q,2)==dimension
                    heading(:)=0;
                else
                    heading=heading-Q*(Q.'*heading);
                end
            end
            headingStrength=norm(heading)^2;
            support=struct('rank',dimension,'minimumStrength',minimumStrength, ...
                'fullPoseSupported',dimension==3,'headingStrengthAfterPosition',headingStrength, ...
                'headingSupported',headingStrength>threshold, ...
                'precisionMeetsFloor',dimension==3 ...
                    && min(eig(admitted-diag([cfg.iss.minimumPositionStrength*[1,1], ...
                        cfg.iss.minimumHeadingStrength])))>=0);
        end

        function packet=headingMeasurements(data,t,cfg)
        % Independent receiver heading in radians; no reliability estimate is required.
        % Interpolate the shortest arc. Carry optional receiver standard deviations
        % with the same bracket, without assuming independent endpoint errors.
            t=t(:);n=numel(t);
            packet=struct('time',t,'heading',nan(n,1), ...
                'valid',false(n,1),'delay',0,'waitSeconds',zeros(n,1));
            if isfield(data,'gnss') && isfield(data.gnss,'heading')
                assert(~isfield(data,'gnssHeading'),'VehicleLocalization:AmbiguousHeading','Supply one heading stream.');
                h=data.gnss;
            elseif isfield(data,'gnssHeading')
                h=data.gnssHeading;
            else
                return
            end
            assert(all(isfield(h,{'time','heading','valid','delay'})) ...
                && isequal(h.delay,0),'VehicleLocalization:InvalidHeadingInput', ...
                'Supply independent heading, validity, time and zero delay.');
            time=h.time(:);angle=h.heading(:);valid=h.valid(:);
            assert(all(isfinite(time)) && all(diff(time)>0) ...
                && numel(angle)==numel(time) ...
                && numel(valid)==numel(time) && all(ismember(valid,[0,1])), ...
                'VehicleLocalization:InvalidHeadingInput','Invalid independent heading packet dimensions.');
            valid=logical(valid) & ~isnan(angle);
            if isfield(h,'headingStdRad')
                sigma=h.headingStdRad(:);
                assert(isnumeric(sigma) && isreal(sigma) && numel(sigma)==numel(time) && ...
                    all(isfinite(sigma(valid)) & sigma(valid)>=0), ...
                    'VehicleLocalization:InvalidHeadingInput','Valid heading standard deviations must be finite, nonnegative radians.');
                packet.headingStdRad=nan(n,1);
            end
            if isempty(time),return;end
            assert(isreal(angle) && all(isfinite(angle(valid))), ...
                'VehicleLocalization:InvalidHeadingInput','Valid heading requires finite radians.');
            maximumBracket=cfg.synchronization.gnssMaximumBracket;
            if isfield(h,'maximumBracketSeconds'),maximumBracket=h.maximumBracketSeconds;end
            validateattributes(maximumBracket,{'numeric'},{'real','finite','positive','scalar'});
            [a,b,w,ok]=observerInternal.frameBrackets(time,t,maximumBracket);
            ok=ok & valid(a) & valid(b);
            if isfield(h,'headingStdRad')
                packet.headingStdRad(ok)=(1-w(ok)).*sigma(a(ok))+w(ok).*sigma(b(ok));
            end
            for k=find(ok).'
                delta=atan2(sin(angle(b(k))-angle(a(k))),cos(angle(b(k))-angle(a(k))));
                packet.heading(k)=atan2(sin(angle(a(k))+w(k)*delta),cos(angle(a(k))+w(k)*delta));
                packet.waitSeconds(k)=time(b(k))-t(k);
            end
            packet.valid=ok;
        end

        function [position,information]=correctGnssOutputPoint(position,information,yaw,alignment)
        % correctGnssOutputPoint Express a receiver position at the observer point.
        % bodyOffset is receiver minus observer point, in forward/left coordinates.
        % An empirical output-point calibration is not a surveyed installation lever.
        % Its covariance and declared heading uncertainty are conservative additions;
        % unreported correlations with the receiver solution remain unknown.
            offset=alignment.bodyOffset(:);C=alignment.bodyCovariance;
            assert(numel(offset)==2 && all(isfinite(offset)) && isequal(size(C),[2,2]) && ...
                all(isfinite(C),'all') && norm(C-C.','fro')<1e-12 && min(eig(C))>=0 && ...
                isscalar(alignment.headingStdRad) && isfinite(alignment.headingStdRad) && alignment.headingStdRad>=0, ...
                'VehicleLocalization:InvalidGnssAlignment','Invalid output-point calibration.');
            if all(offset==0) && all(C==0,'all'),return;end
            R=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];J=[0,-1;1,0];
            position=position-(R*offset).';
            if isempty(information),return;end
            covariance=information\eye(2)+R*C*R.'+alignment.headingStdRad^2*(R*J*offset)*(R*J*offset).';
            information=covariance\eye(2);information=(information+information.')/2;
        end

        %% Intrinsic observer and gain synthesis
        function [next,r]=predict(state,dt,cfg)
        % Body yaw rate is an internal state, constant during the intrinsic step.
            r=state(8);
            A=zeros(8);A(1,2)=1;A(2,3)=1;A(4,5)=1;A(5,6)=1;A(7,8)=1;
            turn=min(max(r,-cfg.maximumBodyYawRate),cfg.maximumBodyYawRate);
            A([3,6],[2,5])=turn^2*eye(2);A([3,6],[3,6])=2*turn*[0,-1;1,0];
            next=(eye(8)-dt*A)\state;
        end

        function [value,H]=outputs(state,~)
        % Project world velocity and inertial acceleration into body axes with R(heading)'.
            angle=state(7);
            worldToBody=[cos(angle),sin(angle);-sin(angle),cos(angle)];
            velocity=worldToBody*state([2,5]);
            acceleration=worldToBody*state([3,6]);
            value=[velocity;acceleration];
            if nargout>1
                J=[0,-1;1,0];
                H=zeros(4,8);
                H(1:2,[2,5])=worldToBody;
                H(3:4,[3,6])=worldToBody;
                H(:,7)=[-J*velocity;-J*acceleration];
            end
        end

        function packet=measurements(speed,vy,ax,ay,velocityValid,accelerationValid,~)
        % Signed body components at the observer output point. Rate has its own row.
            if isscalar(velocityValid),velocityValid=repmat(velocityValid,2,1);end
            if isscalar(accelerationValid),accelerationValid=repmat(accelerationValid,2,1);end
            valid=logical([velocityValid(:);accelerationValid(:)]);
            value=[speed;vy;ax;ay];
            value(~valid)=0;
            packet=struct('value',value,'valid',valid);
        end

        function [Q,residual,audit]=linearizeMotion(state,packet,design,cfg)
            [value,H]=localizationSupport.outputs(state,cfg);
            active=logical(packet.valid);
            % In T coordinates the matched gain uses Q' times the scaled residual.
            rowScale=design.theta.^[-2;-2;-3;-3];
            Q=rowScale(active).*(H(active,:)*design.toPhysical);
            residual=rowScale(active).*(packet.value(active)-value(active));
            audit=struct('innovation',packet.value-value,'valid',active, ...
                'allAuxiliaryOutputsAvailable',all(active),'predicted',value);
        end

        function [next,audit]=correct(state,packet,dt,design,cfg)
            [Q,residual,audit]=localizationSupport.linearizeMotion(state,packet,design,cfg);
            step=dt;
            delta=(design.P+step*(Q.'*Q))\(step*Q.'*residual);
            next=state+design.toPhysical*delta;
            audit.normalizedCorrection=delta;
        end

        function inputs=invariantInputs(cfg)
        % Capture the mathematical inputs used to synthesize and verify the gains.
            z=cfg.invariantObserver;
            fields={'theta','lambda','margin','solver','mapCurvatureLoss','headingRadiusRad'};
            assert(isequal(sort(fieldnames(z)),sort(fields.')), ...
                'VehicleLocalization:StaleInvariantDesign','Regenerate the observer configuration before synthesis.');
            if ~isempty(z.theta)
                validateattributes(z.theta,{'double'},{'scalar','real','finite','positive'});
            end
            validateattributes([z.lambda,z.margin, ...
                cfg.iss.minimumPositionStrength,cfg.iss.minimumHeadingStrength], ...
                {'double'},{'real','finite','positive'});
            validateattributes([cfg.iss.maximumSpeed,cfg.iss.maximumAcceleration,cfg.maximumBodyYawRate],{'double'},{'real','finite','nonnegative'});
            inputs=struct('architecture',"joint-sensor-endpoints-v8",'theta',z.theta, ...
                'lambda',z.lambda,'margin',z.margin,'solver',z.solver, ...
                'iss',cfg.iss,'bodyYawRateBound',cfg.maximumBodyYawRate);
            validateattributes(z.mapCurvatureLoss,{'double'},{'real','finite','scalar','nonnegative'});
            validateattributes(z.headingRadiusRad,{'double'},{'real','finite','scalar','nonnegative'});
            inputs.mapCurvatureLoss=z.mapCurvatureLoss;
            inputs.headingRadiusRad=z.headingRadiusRad;
        end

        function [design,cfg]=synthesize(cfg)
        % Select the gain scale before recovering the metric at that scale.
            cfg.invariantObserver.theta=[];
            [~,cfg.invariantObserver.theta]=observerInternal.regionalGain(cfg,false,true);
            selection="sdp";
            if cfg.maximumBodyYawRate==0,selection="zero-rate";end
            inputs=localizationSupport.invariantInputs(cfg);
            z=cfg.invariantObserver;
            strengths=localizationSupport.poseSourceBounds(cfg);
            gram=regionalMotionGram(inputs);
            options=observerInternal.globalSolverOptions(z.solver);
            yalmip('clear');
            % Normalize the joint disturbance operator [Y,t*I], Y=t*P.
            % Both information bounds constrain the same deployed metric.
            Yp=sdpvar(3,3,'symmetric');Ypsi=sdpvar(2,2,'symmetric');
            Y=blkdiag(Yp,Yp,Ypsi);
            t=sdpvar(1);p=sdpvar(1);m=sdpvar(1);
            common=sdpvar(1);joint=sdpvar(1);b=sdpvar(3,1);
            I=eye(8);C=I([1,4,7],:);
            % Leave numerical room in normalized coordinates before unscaling.
            guard=t*z.margin+sqrt(eps);
            constraints=[t>=0,m>=guard,m*I<=Y,Y<=p*I,[1+p,t;t,1-p]>=0, ...
                diag(b)>=t*gram,common>=z.lambda*t+guard,joint>=common];
            safe=t*C.'*diag(2*min(strengths,[],2)-z.mapCurvatureLoss)*C ...
                -diag([0;b(2:3);0;b(2:3);b(1);0]);

            % With c units of heading reserve, a complete pair retains
            % c/(U^2+c) of its dissipation. Both SDP variables include t.
            speed=[inputs.iss.maximumSpeed/z.theta;inputs.iss.maximumAcceleration/z.theta^2];
            cost=sdpvar(2,1);credit=sdpvar(2,1);
            constraints=[constraints,cost>=0,credit>=0];
            for k=1:2
                u=speed(k);
                constraints=[constraints,[t*u^2+cost(k),t*u;t*u,t-credit(k)]>=0]; %#ok<AGROW>
            end
            % Complete pairs leave only the heading part of the remainder.
            % With zero cost and credit, this loss is covered by b(1).
            heading=sum(cost)+t*(z.headingRadiusRad/4)^2*sum(speed.^2);
            full=t*C.'*diag(2*strengths(:,3)-z.mapCurvatureLoss)*C ...
                +(2/z.theta)*diag([0;credit;0;credit;-heading;t]);
            coupling=localizationSupport.yawCouplingBound(cfg);
            for rate=unique([0,cfg.maximumBodyYawRate])
                A=localizationSupport.fusionMatrices(cfg,[rate,rate^2,coupling,0]);
                drift=Y*A+A.'*Y;
                constraints=[constraints,safe-drift>=common*I,full-drift>=joint*I]; %#ok<AGROW>
            end
            % Minimize the full-sensor disturbance bound under subsequent
            % arbitrary switching. Rescale all factors equally for the solver.
            factors=[m;common;2*joint-common]/sqrt(z.margin);
            result=optimize(constraints,-geomean(factors),options);
            scale=value(t);
            assert(ismember(result.problem,[0,4]) && isfinite(scale) && scale>0 && value(m)>0, ...
                'VehicleLocalization:InfeasibleInvariantDesign','Joint endpoint solve failed: %s.',result.info);
            budget=value(b)/scale;
            budget=budget+max(0,-min(eig(diag(budget)-gram)))+32*eps(max(1,norm(budget)));
            design=struct('P',value(Y)/scale,'lambda',z.lambda, ...
                'inputs',inputs,'scaleSelection',selection,'motionBudget',budget, ...
                'motionHeadingCost',max(value(cost)/scale,0), ...
                'solverStatus',result.problem,'solverInfo',string(result.info));
            design.verification=localizationSupport.verifyInvariantDesign(design,cfg);
            assert(design.verification.certified,'VehicleLocalization:InfeasibleInvariantDesign', ...
                'Recovered metric fails the regional certificate (endpoint maximum %.9g).', ...
                design.verification.worstVertexEigenvalue);
        end

        function v=verifyInvariantDesign(design,cfg)
        % Test the returned numerical matrices independently of the SDP status.
            validateattributes(design.P,{'double'},{'real','finite','size',[8,8]});
            P=design.P;z=cfg.invariantObserver;
            expected=blkdiag(P(1:3,1:3),P(1:3,1:3),P(7:8,7:8));
            strengths=localizationSupport.poseSourceBounds(cfg);
            % At the maximum column norm, the translation Schur complement
            % is concave in squared rate. These two full matrices bound every
            % physical coupling, including intermediate rates and directions.
            rates=unique([0,cfg.maximumBodyYawRate]);
            coupling=localizationSupport.yawCouplingBound(cfg);
            inputs=localizationSupport.invariantInputs(cfg);
            budget=design.motionBudget;
            validateattributes(budget,{'double'},{'real','finite','size',[3,1]});
            gram=regionalMotionGram(inputs);
            loss=[0;budget(2:3);0;budget(2:3);budget(1);0];
            loss([1,4,7])=loss([1,4,7])+inputs.mapCurvatureLoss;
            coversMotion=min(eig(diag(budget)-gram))>=-32*eps(max(1,norm(gram)));
            sourceWorst=-inf(1,size(strengths,2));
            nominalWorst=sourceWorst;
            % Reconstruct the complete-block credits directly from the
            % physical heading allocations, independent of the solver slacks.
            cost=design.motionHeadingCost;
            validateattributes(cost,{'double'},{'real','finite','nonnegative','size',[2,1]});
            speed=[inputs.iss.maximumSpeed/z.theta;inputs.iss.maximumAcceleration/z.theta^2];
            credit=ones(2,1);
            active=speed>0;
            credit(active)=cost(active)./(cost(active)+speed(active).^2);
            motion=(2/z.theta)*[0;credit;0;credit;-sum(cost);1];
            motion(7)=motion(7)-gram(1,1);
            ix=[1,4,7];
            safe=diag(loss);
            safe(ix,ix)=safe(ix,ix)-2*diag(min(strengths,[],2));
            full=-diag(motion);
            full(ix,ix)=full(ix,ix)-diag(2*strengths(:,3)-inputs.mapCurvatureLoss);
            safeWorst=-Inf;jointWorst=-Inf;
            for r=rates
                A=localizationSupport.fusionMatrices(cfg,[r,r^2,coupling,0]);
                M=P*A+A.'*P+z.lambda*eye(8);
                safeWorst=max(safeWorst,max(eig(M+safe)));
                jointWorst=max(jointWorst,max(eig(M+full)));
                for k=1:numel(sourceWorst)
                    bound=M;
                    bound(ix,ix)=bound(ix,ix)-2*diag(strengths(:,k));
                    bound=(bound+bound.')/2;
                    nominalWorst(k)=max(nominalWorst(k),max(eig(bound)));
                    sourceWorst(k)=max(sourceWorst(k),max(eig(bound+diag(loss))));
                end
            end
            worst=max([sourceWorst,safeWorst,jointWorst]);
            vertices=numel(rates);count=vertices;
            eigenvalues=eig((P+P.')/2);
            metricValid=min(eigenvalues)>0 && design.lambda==z.lambda ...
                && isequal(P,P.') && isequal(P,expected);
            reserve=min(min(eigenvalues),-worst);
            valid=metricValid && coversMotion && reserve>=z.margin;
            nominalValid=metricValid && max(nominalWorst)<0;
            % For Y=t*P choose t so norm([Y,t*I])=1. The endpoint margins
            % then act on the same disturbance scale for every metric.
            normalizer=hypot(1,max(eigenvalues));
            m=min(eigenvalues)/normalizer;
            common=(z.lambda-max(safeWorst,jointWorst))/normalizer;
            joint=(z.lambda-jointWorst)/normalizer;
            performance=struct('certified',valid,'matrixInequalities',count, ...
                'totalEndpointInequalities',2*count, ...
                'metricFloor',m,'commonRate',common,'fullRate',joint, ...
                'commonEnergyDecayPerSecond',z.theta*common/2, ...
                'fullEnergyDecayPerSecond',z.theta*joint/2, ...
                'planarRetention',credit,'motionDiagonal',motion, ...
                'commonDisturbanceFactor',Inf,'fullDisturbanceFactor',Inf);
            if valid
                performance.commonDisturbanceFactor=2/(common*sqrt(m));
                performance.fullDisturbanceFactor=2/sqrt(m*common*(2*joint-common));
            end
            yawRateGain=NaN;
            if valid
                % The rate diagonal of the inverse is the reciprocal Schur pivot.
                yawRateGain=1/(P(8,8)-(P(7,8)/sqrt(P(7,7)))^2);
            end
            scope="Local continuous-time bounds require the configured pose floor, heading radius, operating domain and small disturbances. The full-sensor bound requires informative LiDAR, complete GNSS pose and all five motion rows. The lateral design domain and the sampled observer require separate checks.";
            if inputs.headingRadiusRad==0
                scope="Algebraic gain and motion-margin certificate at zero heading radius. Local pose-neighborhood ISS requires a positive heading radius.";
            end
            v=struct('certified',valid,'nominalFusionLmiVerified',nominalValid,'worstVertexEigenvalue',worst, ...
                'vertices',vertices,'matrixInequalities',count, ...
                'minimumEigenvalueP',min(eigenvalues),'maximumEigenvalueP',max(eigenvalues), ...
                'intrinsicRateState',true,'zeroSpeedDivision',false,'zeroSpeedCertified',false, ...
                'actualOverlapCertified',false,'operatingSet',struct('assumedInvariant',true, ...
                    'invarianceVerified',false,'speedInterval',[0,cfg.iss.maximumSpeed], ...
                    'positiveHeadingRadius',inputs.headingRadiusRad>0,'nonlinearConclusionConditional',true), ...
                'nominalFusion',struct('certified',nominalValid,'vertices',vertices,'matrixInequalities',count, ...
                    'coversGnssAbsent',nominalValid,'completeGnssPose',true,'coversZeroLidarInformation',nominalValid, ...
                    'worstEigenvalue',struct('gnssOnly',nominalWorst(1),'lidarOnly',nominalWorst(2),'both',nominalWorst(3))), ...
                'directionalLoss',struct('lmiVerified',valid,'diagonal',loss, ...
                    'worstEigenvalue',struct('gnssOnly',sourceWorst(1),'lidarOnly',sourceWorst(2),'both',sourceWorst(3))), ...
                'multiSensor',performance,'additionalOutputCount',4,'matchedAuxiliaryGain',true, ...
                'yawRateGainPerSecond',yawRateGain,'independentYawRateCorrection',true, ...
                'upstreamYawRateRequired',false,'allAuxiliaryOutputsRequired',false,'scope',scope);
        end

        function runtime=runtime(cfg)
            h=cfg.invariantDesign;theta=cfg.invariantObserver.theta;
            assert(isfield(h,'inputs') && isequaln(h.inputs,localizationSupport.invariantInputs(cfg)), ...
                'VehicleLocalization:StaleInvariantDesign','Temporary gains use different inputs; solve after configuring this run.');
            v=localizationSupport.verifyInvariantDesign(h,cfg);
            assert(v.certified,'VehicleLocalization:InfeasibleInvariantDesign','Temporary gains fail the recovered-metric certificate.');
            toPhysical=diag(theta.^[1,2,3,1,2,3,1,2]);
            E=eye(8);L=toPhysical*(h.P\[E(:,[1,4,7]),E(:,8)/theta^2]);
            matched=struct('P',h.P,'T',toPhysical,'theta',theta,'scalingExponents',[1;2;3;1;2;3;1;2], ...
                'metricSource',"Regional endpoint LMIs");
            runtime=struct('kind',cfg.kind,'P',h.P,'theta',theta,'toPhysical',toPhysical, ...
                'linearOutputGain',L, ...
                'lidarMatched',matched,'continuousCertificate',struct('design',h,'verification',v), ...
                'nominalFusionLmiVerified',v.nominalFusionLmiVerified, ...
                'designRoute',"Physical GNSS pose, order-normalized body outputs and scan-to-map Gaussian feature score", ...
                'actualOverlapCertified',false,'sampledSystemCertified',false,'scope',v.scope);
        end

        %% Finite nonlinear increment identities
        function [F,H,Hgnss]=secants(x,xhat,cfg)
        % Secants of the physical plant drift and its outputs.
        % These identities are finite differences, including at equal states.
            arguments
                x (8,1) double {mustBeReal,mustBeFinite}
                xhat (8,1) double {mustBeReal,mustBeFinite}
                cfg (1,1) struct
            end
            e=x-xhat;m=(x+xhat)/2;v=m([2,5]);a=m([3,6]);
            J=[0,-1;1,0];half=e(7)/2;
            r=x(8);rh=xhat(8);rm=(r+rh)/2;
            cardinal=1;if half~=0,cardinal=sin(half)/half;end
            F=zeros(8);F(1,2)=1;F(2,3)=1;F(4,5)=1;F(5,6)=1;F(7,8)=1;
            F([3,6],[2,5])=(r^2+rh^2)/2*eye(2);
            F([3,6],[3,6])=2*rm*J;F([3,6],8)=2*rm*v+2*J*a;
            % Exact symmetric product difference for R(-heading)*w.
            [~,H]=localizationSupport.outputs(m,cfg);
            H(:,[2,3,5,6])=cos(half)*H(:,[2,3,5,6]);
            H(:,7)=cardinal*H(:,7);
            Hgnss=zeros(3,8);Hgnss(:,[1,4,7])=eye(3);
        end

        function N=measurementSecant(v,a,vm,am)
        % Exact packet increment from ONE primitive [dv(2); da(2)] vector.
        % Signed components pass primitive sensor errors through directly.
            arguments
                v (2,1) double {mustBeReal,mustBeFinite}
                a (2,1) double {mustBeReal,mustBeFinite}
                vm (2,1) double {mustBeReal,mustBeFinite}
                am (2,1) double {mustBeReal,mustBeFinite}
            end
            N=eye(4);
        end

        %% Nominal fusion coefficient polytope
        function bound=yawCouplingBound(cfg,rateMagnitude)
        % Unscaled jerk-error column. At zero rate bound the saturation is constant.
            if nargin<2,rateMagnitude=cfg.maximumBodyYawRate;end
            if cfg.maximumBodyYawRate==0
                bound=zeros(size(rateMagnitude));
            else
                bound=2*(cfg.iss.maximumAcceleration+cfg.iss.maximumSpeed*rateMagnitude);
            end
        end

        function vertices=fusionVertices(cfg)
        % After orthogonal congruence only |r| and the norm of the rate column
        % matter. The chord and three tangents enclose the lifted parabola.
            R=cfg.maximumBodyYawRate;V=cfg.iss.maximumSpeed;A=cfg.iss.maximumAcceleration;
            validateattributes([R,V,A],{'double'},{'real','finite','nonnegative'});
            rate=R*[0;1/4;3/4;1];squaredRate=R^2*[0;0;1/2;1];
            vertices=unique([rate,squaredRate,localizationSupport.yawCouplingBound(cfg,rate),zeros(4,1)],'rows','stable');
        end

        function f=fusionFeatures(v,a,r)
        % Physical body-rate column of the Cartesian drift Jacobian.
            c=2*(r*v(:)+[-a(2);a(1)]);
            f=[r,r^2,c.'];
        end

        function A=fusionMatrices(cfg,f)
            t=cfg.invariantObserver.theta;
            A=zeros(8);A(1,2)=1;A(2,3)=1;A(4,5)=1;A(5,6)=1;A(7,8)=1;
            A([3,6],[2,5])=f(2)/t^2*eye(2);A([3,6],[3,6])=2*f(1)/t*[0,-1;1,0];
            A([3,6],8)=f(3:4).'/t^2;
        end

        function [strengths,required]=poseSourceBounds(cfg)
        % Diagonal entries for complete GNSS, informative LiDAR and both.
            lidar=[cfg.iss.minimumPositionStrength*[1;1];cfg.iss.minimumHeadingStrength];
            gnss=ones(3,1);strengths=[gnss,lidar,gnss+lidar];
            if all(lidar<=gnss)
                required=2;
            elseif all(gnss<=lidar)
                required=1;
            else
                required=[1,2];
            end
        end

        %% LiDAR measurement and correction
        function gram=decomposeLidarGram(matrix)
        % Preserve the nullspace of the sampled pose metric.
            arguments
                matrix (3,3) double {mustBeReal,mustBeFinite}
            end
            assert(norm(matrix-matrix.','fro')<=1e-10*max(1,norm(matrix,'fro')), ...
                'VehicleLocalization:InvalidLidarGram','The LiDAR Gram must be symmetric.');
            I=matrix/2+matrix.'/2;
            [U,E]=eig(I);[values,order]=sort(diag(E));U=U(:,order);
            tolerance=1e-10*max(1,max(abs(values)));
            assert(min(values)>=-tolerance,'VehicleLocalization:InvalidLidarGram', ...
                'The LiDAR Gram must be positive semidefinite.');
            values=max(values,0); % Remove negative roundoff only; do not fill nullspaces.
            S=U*diag(values)*U.';
            informationTrace=sum(values);dimension=0;condition=Inf;
            if values(end)>0
                relative=values/values(end);
                dimension=sum(relative)^2/sum(relative.^2);
                if values(1)>0,condition=values(end)/values(1);end
            end
            gram=struct('matrix',S/2+S.'/2, ...
                'eigenvectors',U,'eigenvalues',values, ...
                'rank',nnz(values>tolerance), ...
                'trace',informationTrace,'minimumEigenvalue',values(1), ...
                'conditionNumber',condition,'effectiveDimension',dimension);
        end

        function [correction,audit,scaledLoss] = computeLidarMatchedCorrection(measurement,pose,poseJacobian,design,options)
        % Implicit LiDAR correction at one fixed score linearization.
        % Inject the pose ascent directly through L. The local PSD matrix
        % determines the affine implicit step and its numerical diagnostics.
            arguments
                measurement (1,1) struct
                pose (3,1) double {mustBeReal,mustBeFinite}
                poseJacobian double {mustBeReal,mustBeFinite}
                design (1,1) struct
                options.StepSize (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
            end
            assert(all(isfield(design,{'P','T','theta'})) && all(ismember(fieldnames(design), ...
                {'P','T','theta','scalingExponents','metricSource'})), ...
                'VehicleLocalization:StaleInvariantDesign','Supply the current LiDAR injection metric.');
            P=design.P;T=design.T;theta=design.theta;n=size(P,1);
            assert(isreal(P) && isequal(size(P),[n,n]) && all(isfinite(P),'all') && ...
                norm(P-P.','fro')<=1e-12*max(1,norm(P,'fro')), ...
                'VehicleLocalization:InvalidLidarMetric','P must be finite symmetric positive definite.');
            [metricFactor,flag]=chol((P+P.')/2,'lower');
            assert(flag==0 && isequal(size(T),[n,n]) && isreal(T) && all(isfinite(T),'all') ...
                && rcond(T)>eps && isequal(size(poseJacobian),[3,n]), ...
                'VehicleLocalization:InvalidLidarMetric','Require SPD P, nonsingular fixed T and a 3-by-n pose Jacobian.');
            validateattributes(theta,{'numeric'},{'real','finite','positive','scalar'});
            assert(isfield(measurement,'gradient'),'VehicleLocalization:InvalidLidarMeasurement', ...
                'Supply the score cost gradient evaluated at the query pose.');
            assert(~any(isfield(measurement,{'pose','residual','jacobian','weights','information','pairPrecision','gramDenominator'})), ...
                'VehicleLocalization:AmbiguousLidarMeasurement','Supply only the gradient and its effective Gram at the query pose.');
            assert(isfield(measurement,'linearizationPose') && isequal(measurement.linearizationPose(:),pose), ...
                'VehicleLocalization:StaleLidarLinearization','Evaluate the gradient at the supplied query pose.');
            gradient=measurement.gradient(:);
            assert(numel(gradient)==3 && isreal(gradient) && all(isfinite(gradient)), ...
                'VehicleLocalization:InvalidLidarGradient','The pose gradient must contain three finite values.');
            assert(isfield(measurement,'gram'),'VehicleLocalization:MissingLidarGram', ...
                'The LiDAR feedback requires the effective Gram at the query pose.');
            gram=localizationSupport.decomposeLidarGram(measurement.gram);
            poseAscent=-gradient;
            feedbackFactor=sqrt(gram.eigenvalues).*gram.eigenvectors.';
            feedbackGram=feedbackFactor.'*feedbackFactor;
            C=poseJacobian*T;
            force=(C.'*poseAscent)/theta;
            rate=T*(metricFactor.'\(metricFactor\force));
            % Work in the at-most-three-dimensional pose subspace of whitened
            % state space to apply the frozen effective Gram implicitly.
            [basis,R]=qr((C/metricFactor.').','econ');
            factor=feedbackFactor*R.'/sqrt(theta);
            [~,singular,V]=svd(factor,'econ','vector');
            directions=basis*V;
            peak=max(singular);step=options.StepSize;
            scale=hypot(1/sqrt(step),singular);
            coefficients=(V.'*(R*poseAscent))/theta;
            correction=T*(metricFactor.'\(directions*((coefficients./scale)./scale)));
            loss=directions*diag((singular./scale).^2)*directions.';
            if nargout>2
                % I minus the frozen-channel transition in scaled coordinates.
                scaledLoss=metricFactor.'\(loss*metricFactor.');
            end
            energyRatio=norm(eye(n)-loss,2)^2;
            audit=struct('gram',gram,'feedbackGram',feedbackGram,'poseAscent',poseAscent,'C',C,'dissipationMatrix',C.'*(feedbackGram/theta)*C, ...
                'continuousCorrection',rate, ...
                'maximumDissipationEigenvalue',peak^2,'requestedStep',options.StepSize, ...
                'appliedStep',step, ...
                'jumpMaximumEnergyRatio',energyRatio, ...
                'jumpNonexpansive',energyRatio<=1+1e-10, ...
                'representation',"predictedPoseGradient", ...
                'scope',"Fixed-metric locally affine LiDAR channel only; no full-system or outage ISS claim");
        end

        function [packet,evaluateFrozen,heat]=evaluateOverlapGradient(map,scan,pose,cfg)
        % Pose gradient of the negative score. evaluateFrozen uses the same crop,
        % view-conditioned map, scan weights and moments for additional poses.
        % heat provides the semantic seed, widths and fixed-crop scale evaluator.
            arguments
                map (1,1) struct
                scan (1,1) struct
                pose (3,1) double {mustBeReal,mustBeFinite}
                cfg (1,1) struct=overlapGradientConfig()
            end
            assert(all(ismember(fieldnames(cfg),{'localMapRadius','alignedGeometry'})), ...
                'VehicleLocalization:StaleLidarScore','Regenerate the LiDAR settings with overlapGradientConfig().');
            timer=tic;
            [fixed,moving]=localizationSupport.prepareLocalFeatures(map,scan,pose,cfg);
            geometry=isfield(cfg,'alignedGeometry') && cfg.alignedGeometry;
            [packet,evaluateFrozen]=observerInternal.scanToMapFeatureScore(fixed,moving,pose,cfg.localMapRadius,geometry);
            if nargout>2
                heat=observerInternal.gaussianScaleSpace(fixed,moving,pose,cfg.localMapRadius);
            end
            packet.seconds=toc(timer);
        end

        function [fixed,moving]=prepareLocalFeatures(map,scan,pose,cfg)
            validateattributes(cfg.localMapRadius,{'numeric'},{'real','finite','scalar','positive'});
            local=localizationSupport.selectLocalProbabilityCloud(map,pose.',cfg.localMapRadius);
            if ~any(local.components.mixtureWeight>0) || scan.components.numComponents==0
                fixed=[];moving=[];return
            end
            local=localizationSupport.conditionSemanticMapOnView(local,pose.');
            [fixed,moving]=localizationSupport.prepareSemanticRegistration(local,scan);
            if isfield(fixed,'viewReliability')
                reliability=double(fixed.viewReliability(:));
                assert(numel(reliability)==fixed.numComponents && isreal(reliability) && all(reliability>=0 & reliability<=1), ...
                    'VehicleLocalization:InvalidViewReliability','Map view reliability must be in [0,1].');
                fixed.mixtureWeight=fixed.mixtureWeight.*reliability;
            end
            if isfield(moving,'temporalStability')
                stability=double(moving.temporalStability(:));
                assert(numel(stability)==moving.numComponents && isreal(stability) && all(stability>=0 & stability<=1), ...
                    'VehicleLocalization:InvalidTemporalStability','Temporal stability must be in [0,1].');
                moving.mixtureWeight=moving.mixtureWeight.*stability;
            end
            fixed.mean=fixed.mean-pose(1:2).';
        end

        %% Semantic mixture geometry
        function evidence = getHeightEvidence(cloud)
        % Current-acquisition XYZ evidence may accompany a pooled XY cloud.
        % It is not asserted to be the joint distribution of that pooled cloud.
            c=cloud.components;n=c.numComponents;
            evidence=struct('mean',zeros(n,3),'covariance',zeros(3,3,n), ...
                'available',false(n,1));
            if isfield(cloud,'heightEvidence')
                evidence=cloud.heightEvidence;
            elseif size(c.mean,2)==3
                evidence.mean=c.mean;evidence.covariance=c.covariance;
                evidence.available=true(n,1);
            elseif all(isfield(c,{'meanXYZ','covarianceXYZ','heightAvailable'}))
                evidence.mean=c.meanXYZ;evidence.covariance=c.covarianceXYZ;
                evidence.available=logical(c.heightAvailable(:));
            end
            assert(isequal(size(evidence.mean),[n 3]) && ...
                size(evidence.covariance,1)==3 && size(evidence.covariance,2)==3 && ...
                size(evidence.covariance,3)==n && numel(evidence.available)==n, ...
                'VehicleLocalization:InvalidHeightEvidence','Height evidence must align with cloud components.');
            use=logical(evidence.available(:));evidence.available=use;
            assert(isreal(evidence.mean)&&isreal(evidence.covariance) && ...
                all(isfinite(evidence.mean(use,:)),'all') && ...
                all(isfinite(evidence.covariance(:,:,use)),'all'), ...
                'VehicleLocalization:InvalidHeightEvidence','Available height evidence must be finite and real.');
        end

        function status = validateRegistrationCalibration(fixedCloud,movingCloud)
        % Require matching explicit extrinsic provenance for map/source/history.
            assert(isfield(fixedCloud,'frameCalibration') && isfield(movingCloud,'frameCalibration'), ...
                'VehicleLocalization:MissingCalibration','Both clouds require frameCalibration.');
            fixed=validateLidarFrameCalibration(fixedCloud.frameCalibration);
            moving=validateLidarFrameCalibration(movingCloud.frameCalibration);
            same=norm(fixed.rotation-moving.rotation,'fro')<1e-8 && ...
                norm(fixed.translation-moving.translation)<1e-8;
            assert(same,'VehicleLocalization:CalibrationMismatch', ...
                'Map and source require the same frame calibration; rebuild the map with the selected transform.');
            status="verifiedTransform";
        end

        function projected = projectSemanticProbabilityCloud(cloud, dimension)
        % projectSemanticProbabilityCloud: Select XYZ or its exact XY marginal.
        % Mixture mass is unchanged. Height is a normalized conditional density,
        % not a second peak amplitude or an extra length-dependent mixture weight.
            assert(isscalar(dimension) && ismember(dimension,[2 3]), 'Expected dimension 2 or 3.');
            source = mappingSupport.validateSemanticProbabilityCloud(cloud);
            if dimension == 3 && size(source.mean,2)==2
                assert(isfield(source,'heightAvailable') && all(source.heightAvailable), ...
                    'VehicleLocalization:HeightUnavailable','This cloud has no complete height model.');
                means = source.meanXYZ;
                covariance = source.covarianceXYZ;
            else
                means = source.mean(:,1:dimension);
                covariance = source.covariance(1:dimension,1:dimension,:);
            end
            components = struct('semanticName',source.semanticName,'mean',means, ...
                'covariance',covariance,'mixtureWeight',source.mixtureWeight,'numComponents',source.numComponents);
            for name=["semanticProbability","occupancyProbability","supportAmplitude","repeatability", ...
                    "temporalStability","detectionFrameCount","viewReliability","exposureWeight"]
                if isfield(source,name), components.(name)=source.(name); end
            end
            projected = struct('components',components,'dimension',dimension);
            if isfield(source,'intrinsicCovariance'),projected.components.intrinsicCovariance=source.intrinsicCovariance;end
            if isfield(cloud,'frameCalibration'), projected.frameCalibration=cloud.frameCalibration; end
            if isfield(cloud,'coordinateFrame'), projected.coordinateFrame=cloud.coordinateFrame; end
            if dimension==2 && isfield(cloud,'landmarkViews'),projected.landmarkViews=cloud.landmarkViews;end
            if dimension==3 && isfield(cloud,'spatialCoordinateFrame')
                projected.coordinateFrame=cloud.spatialCoordinateFrame;
            end
        end

        function [fixed,moving]=prepareSemanticRegistration(fixedCloud,movingCloud)
        % The planar observer uses the exact XY marginal of each observation.
            localizationSupport.validateRegistrationCalibration(fixedCloud,movingCloud);
            fixed=localizationSupport.projectSemanticProbabilityCloud(fixedCloud,2).components;
            moving=localizationSupport.projectSemanticProbabilityCloud(movingCloud,2).components;
        end

        function [fixed,indices]=selectLocalProbabilityCloud(map,seed,radius)
        % selectLocalProbabilityCloud Select map components without changing their priors.
            c=map.components;keep=sum((c.mean(:,1:2)-seed(1:2)).^2,2)<=radius^2;
            % A local subcloud retains original priors, not whole-map normalization
            % claims such as totalMass/classTotalMass for components outside the crop.
            fixed=struct('components',struct());
            for name=["frameCalibration","coordinateFrame","dimension"]
                if isfield(map,name),fixed.(name)=map.(name);end
            end
            fixed.components.mean=c.mean(keep,:);
            fixed.components.covariance=c.covariance(:,:,keep);
            fixed.components.numComponents=nnz(keep);indices=find(keep);
            if isfield(map,'landmarkViews')
                fixed.landmarkViews=map.landmarkViews;
                fixed.landmarkViews.observations=map.landmarkViews.observations(keep);
            end
            for name=["semanticName","mixtureWeight","repeatability","semanticProbability","occupancyProbability", ...
                    "supportAmplitude","meanXYZ","heightAvailable","componentId","viewReliability","exposureWeight"]
                if isfield(c,name),fixed.components.(name)=c.(name)(keep,:);end
            end
            if isfield(c,'covarianceXYZ'),fixed.components.covarianceXYZ=c.covarianceXYZ(:,:,keep);end
            if isfield(c,'intrinsicCovariance'),fixed.components.intrinsicCovariance=c.intrinsicCovariance(:,:,keep);end
            if isfield(map,'heightEvidence')
                e=map.heightEvidence;fixed.heightEvidence=e;
                fixed.heightEvidence.mean=e.mean(keep,:);
                fixed.heightEvidence.covariance=e.covariance(:,:,keep);
                fixed.heightEvidence.available=e.available(keep);
            end
        end

        function [cloud,details]=conditionSemanticMapOnView(cloud,predicted)
        % conditionSemanticMapOnView Evaluate a frozen map at the predicted origin.
        % Relative kernel weights determine mean and within-plus-between scatter.
        % Intrinsic scatter retains within-acquisition shape separately from drift
        % between acquisition centers, for partial sign surface compatibility.
        % Absolute nearest-view distance continuously reduces influence where the
        % mapping drive supplies little view support. It is not a pose observation.
        % The solver freezes these map moments for its solve. Reported information
        % is conditional on this view and is not a calibrated or independent posterior.
            details=struct('enabled',false,'conditionedComponents',0,'queryOrigin',predicted, ...
                'informationCalibrated',false);
            if ~isfield(cloud,'landmarkViews'),return;end
            validateattributes(predicted,{'numeric'},{'vector','numel',3,'finite','real'});
            predicted=double(predicted(:).');model=cloud.landmarkViews;cfg=model.config;
            validateLandmarkViewConfig(cfg);
            n=cloud.components.numComponents;
            assert(model.schemaVersion==1 && iscell(model.observations)&&numel(model.observations)==n, ...
                'VehicleLocalization:InvalidLandmarkViews','Map view arrays must align with component indices.');
            cloud.components.viewReliability=ones(n,1);modeled=ismember(cloud.components.semanticName,cfg.pointClasses);
            cloud.components.intrinsicCovariance=zeros(2,2,n);
            cloud.components.viewReliability(modeled)=0;
            for id=find(modeled).'
                o=model.observations{id};if isempty(o),continue;end
                assert(isnumeric(o)&&isreal(o)&&size(o,2)==9&&all(isfinite(o),'all'), ...
                    'VehicleLocalization:InvalidLandmarkViews','Require finite acquisition-origin and Gaussian observation rows.');
                yaw=atan2(sin(o(:,3)-predicted(3)),cos(o(:,3)-predicted(3)));
                o=o(abs(yaw)<=cfg.maximumHeadingDifference,:);if isempty(o),continue;end
                d2=sum((o(:,1:2)-predicted(1:2)).^2,2);minimum=min(d2);
                w=exp(-.5*(d2-minimum)/cfg.bandwidth^2);w=w/sum(w);
                mu=sum(o(:,4:5).*w,1);delta=o(:,4:5)-mu;
                intrinsic=[sum(w.*o(:,6)),sum(w.*o(:,7));sum(w.*o(:,7)),sum(w.*o(:,8))];
                cloud.components.intrinsicCovariance(:,:,id)=intrinsic;
                S=intrinsic+delta.'*(delta.*w);
                [V,E]=eig((S+S.')/2,'vector');S=V*diag(max(E,cfg.varianceFloor))*V.';
                cloud.components.mean(id,:)=mu;cloud.components.covariance(:,:,id)=(S+S.')/2;
                cloud.components.viewReliability(id)=exp(-.5*minimum/cfg.coverageScale^2);
                details.conditionedComponents=details.conditionedComponents+1;
            end
            details.enabled=true;details.queryOrigin=predicted;
            details.modeledComponents=nnz(modeled);
            details.effectiveSupport=sum(cloud.components.viewReliability(modeled));
            cloud.landmarkViewConditioning=details;
        end

        function [cloud,groups]=canonicalizeSemanticCloud(cloud,radius,classes)
        % canonicalizeSemanticCloud Merge same-class point components closer than radius.
        % Greedy grouping in descending weight order: a component joins the first
        % group whose weighted centroid lies within radius, otherwise it starts one.
        % Each group becomes one Gaussian by moment matching (weighted mean, within
        % plus between scatter, summed weights), so class mass and the first two
        % moments of the mixture are preserved. Quality fields become weighted means,
        % counts maxima, frame masks unions; identifiers and any other per-component
        % field follow the heaviest member. Line classes (curb, facade) are never
        % merged. A radius of zero returns the cloud unchanged. groups lists the
        % original member indices of every output component in output order.
            arguments
                cloud (1,1) struct
                radius (1,1) double {mustBeNonnegative,mustBeFinite}
                classes (1,:) string=["pole","trafficSign"]
            end
            c=cloud.components;n=c.numComponents;groups=num2cell((1:n).');
            if radius<=0 || n<2,return;end
            assert(~isfield(cloud,'landmarkViews'),'VehicleLocalization:ViewMapAlreadyCanonical', ...
                'View-conditioned maps have already grouped point landmarks offline.');
            % Only relative weights matter, so a common scale of the stored prior
            % cannot change the grouping or the merged statistics.
            names=string(c.semanticName(:));w=double(c.mixtureWeight(:));w=max(w/max(max(w),realmin),eps);
            groups=cell(0,1);
            for name=unique(names).'
                idx=find(names==name);
                if ~ismember(name,classes) || numel(idx)<2,groups=[groups;num2cell(idx)];continue;end %#ok<AGROW>
                [~,order]=sort(w(idx),'descend');idx=idx(order);xy=c.mean(idx,1:2);
                centroid=zeros(numel(idx),2);mass=zeros(numel(idx),1);member=cell(numel(idx),1);count=0;
                for i=1:numel(idx)
                    j=0;
                    if count>0
                        [d,j]=min(sum((centroid(1:count,:)-xy(i,:)).^2,2));
                        if d>radius^2,j=0;end
                    end
                    if j>0
                        centroid(j,:)=(centroid(j,:)*mass(j)+xy(i,:)*w(idx(i)))/(mass(j)+w(idx(i)));
                        mass(j)=mass(j)+w(idx(i));member{j}(end+1,1)=idx(i);
                    else
                        count=count+1;centroid(count,:)=xy(i,:);mass(count)=w(idx(i));member{count}=idx(i);
                    end
                end
                groups=[groups;member(1:count)]; %#ok<AGROW>
            end
            [~,order]=sort(cellfun(@min,groups));groups=groups(order);
            m=numel(groups);heavy=zeros(m,1);merged=false(m,1);
            for g=1:m
                [~,j]=max(w(groups{g}));heavy(g)=groups{g}(j);merged(g)=numel(groups{g})>1;
            end
            % Every output component starts as its heaviest member; merged groups are
            % then overwritten with their moment-matched statistics.
            out=struct();
            for field=string(fieldnames(c)).'
                v=c.(field);
                if field=="numComponents",out.(field)=m;
                elseif ndims(v)==3 && size(v,3)==n,out.(field)=v(:,:,heavy);
                elseif ismatrix(v) && size(v,1)==n,out.(field)=v(heavy,:);
                else,out.(field)=v;
                end
            end
            fields=string(fieldnames(c)).';
            for g=find(merged).'
                i=groups{g};wi=w(i);total=sum(wi);
                out.mean(g,:)=sum(c.mean(i,:).*wi,1)/total;
                out.covariance(:,:,g)=geometryMomentMatch(c.covariance(:,:,i),c.mean(i,:),out.mean(g,:),wi);
                for field=intersect(["mixtureWeight","classMixtureWeight","mass","referenceMass","exposureWeight"],fields)
                    out.(field)(g)=sum(double(c.(field)(i)));
                end
                for field=intersect(["temporalStability","semanticProbability","occupancyProbability"],fields)
                    out.(field)(g)=sum(double(c.(field)(i)).*wi)/total;
                end
                for field=intersect(["repeatability","detectionFrameCount"],fields)
                    out.(field)(g)=max(double(c.(field)(i)));
                end
                if isfield(c,'detectionFrameMask'),out.detectionFrameMask(g,:)=any(c.detectionFrameMask(i,:),1);end
                if isfield(c,'heightAvailable')
                    % The XYZ moments must marginalize exactly to the XY moments, so a
                    % merged component carries height only when every member does.
                    if all(c.heightAvailable(i))
                        out.heightAvailable(g)=true;mu=sum(c.meanXYZ(i,:).*wi,1)/total;mu(1:2)=out.mean(g,1:2);
                        S=geometryMomentMatch(c.covarianceXYZ(:,:,i),c.meanXYZ(i,:),mu,wi);S(1:2,1:2)=out.covariance(:,:,g);
                        out.meanXYZ(g,:)=mu;out.covarianceXYZ(:,:,g)=S;
                    else
                        out.heightAvailable(g)=false;out.meanXYZ(g,:)=[out.mean(g,1:2),0];
                        out.covarianceXYZ(:,:,g)=blkdiag(out.covariance(:,:,g),1);
                    end
                end
            end
            cloud.components=out;
            if isfield(cloud,'heightEvidence')
                h=cloud.heightEvidence;e=h;e.mean=h.mean(heavy,:);e.covariance=h.covariance(:,:,heavy);e.available=h.available(heavy);
                for g=find(merged).'
                    i=groups{g};wi=w(i);e.available(g)=all(h.available(i));
                    if e.available(g)
                        mu=sum(h.mean(i,:).*wi,1)/sum(wi);e.mean(g,:)=mu;e.covariance(:,:,g)=geometryMomentMatch(h.covariance(:,:,i),h.mean(i,:),mu,wi);
                    else
                        e.mean(g,:)=0;e.covariance(:,:,g)=eye(size(h.covariance,1));
                    end
                end
                cloud.heightEvidence=e;
            end
        end

        %% Sensor tilt and extrinsic calibration
        function tilt=estimateLidarImuTilt(imu,wheel,queryTime,cfg)
        % estimateLidarImuTilt Replay the streaming filter using past packets only.
        % imu arrivalTime/deviceTime, specificForce, angularVelocity; wheel
        % arrivalTime/speed. Query times are packet-arrival clock times, in seconds.
            if nargin<4,cfg=lidarImuTiltConfig();end
            queryTime=queryTime(:);n=numel(queryTime);
            assert(all(diff(queryTime)>0),'VehicleLocalization:InvalidTiltClock','Queries must increase.');
            assert(all(diff(imu.arrivalTime)>0) && all(diff(imu.deviceTime)>0) && ...
                all(diff(wheel.arrivalTime)>0),'VehicleLocalization:InvalidTiltClock','Sensor clocks must increase.');
            rotation=repmat(eye(3),1,1,n);angles=zeros(n,2);valid=false(n,1);aligned=valid;
            age=nan(n,1);sourceIndex=zeros(n,1);state=[];i=0;j=0;latest=eye(3);last=struct();
            for k=1:n
                while i<numel(imu.arrivalTime) && imu.arrivalTime(i+1)<=queryTime(k)
                    i=i+1;
                    while j<numel(wheel.arrivalTime) && wheel.arrivalTime(j+1)<=imu.arrivalTime(i),j=j+1;end
                    if j==0,continue;end
                    assert(imu.arrivalTime(i)-wheel.arrivalTime(j)<=cfg.maximumWheelAgeSeconds, ...
                        'VehicleLocalization:TiltWheelGap','Tilt compensation requires a current wheel sample.');
                    sample=struct('time',imu.deviceTime(i),'specificForce',imu.specificForce(i,:), ...
                        'angularVelocity',imu.angularVelocity(i,:));
                    [latest,state,last]=localizationSupport.updateLidarImuTilt(sample,wheel.speed(j),state,cfg);
                end
                if ~isempty(state)
                    age(k)=queryTime(k)-imu.arrivalTime(i);
                    assert(age(k)<=cfg.maximumImuAgeSeconds,'VehicleLocalization:TiltImuGap','Latest IMU sample is stale.');
                    rotation(:,:,k)=latest;angles(k,:)=[last.roll,last.pitch];valid(k)=true;aligned(k)=last.aligned;sourceIndex(k)=i;
                end
            end
            tilt=struct('rotation',rotation,'angles',angles,'valid',valid,'aligned',aligned, ...
                'ageSeconds',age,'sourceIndex',sourceIndex,'time',queryTime,'configuration',cfg, ...
                'schemaVersion',1,'source',"front-ouster-raw-imu",'referencePoseUsed',false,'causal',true);
        end

        function [filtered,rate]=filterSignalWithRate(time,signal,timeConstant)
        % Causal first-order state filter; rate comes from tau*xDot=u-x.
        % This is a bandwidth-limited rate estimate with lag, not an exact
        % derivative of the measured signal. No measurement difference is used.
            arguments
                time (:,1) double {mustBeReal,mustBeFinite}
                signal (:,:) double {mustBeReal,mustBeFinite}
                timeConstant (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
            end
            assert(~isempty(time) && size(signal,1)==numel(time) && all(diff(time)>0), ...
                'VehicleLocalization:InvalidRateFilter','Require aligned samples on an increasing clock.');
            filtered=signal;rate=zeros(size(signal));
            for k=2:numel(time)
                blend=-expm1(-(time(k)-time(k-1))/timeConstant);
                filtered(k,:)=filtered(k-1,:)+blend*(signal(k,:)-filtered(k-1,:));
                rate(k,:)=(signal(k,:)-filtered(k,:))/timeConstant;
            end
        end

        function [rotation,rate]=levelingRotation(roll,pitch,bodyRate)
        % Yaw-free leveling rotation and its analytic Euler-kinematic rate.
            arguments
                roll (1,1) double {mustBeReal,mustBeFinite}
                pitch (1,1) double {mustBeReal,mustBeFinite}
                bodyRate (3,1) double {mustBeReal,mustBeFinite}
            end
            cr=cos(roll);sr=sin(roll);cp=cos(pitch);sp=sin(pitch);
            assert(abs(cp)>1e-6,'VehicleLocalization:SingularTilt','Pitch is outside the Euler chart.');
            Rx=[1,0,0;0,cr,-sr;0,sr,cr];Ry=[cp,0,sp;0,1,0;-sp,0,cp];
            dRx=[0,0,0;0,-sr,-cr;0,cr,-sr];dRy=[-sp,0,cp;0,0,0;-cp,0,-sp];
            rollRate=bodyRate(1)+tan(pitch)*(sr*bodyRate(2)+cr*bodyRate(3));
            pitchRate=cr*bodyRate(2)-sr*bodyRate(3);
            rotation=Ry*Rx;rate=dRy*Rx*pitchRate+Ry*dRx*rollRate;
        end

        function acceleration=transportPlanarAcceleration(acceleration,yawRate,yawAcceleration,offset)
        % Transport from a reference point to the body-frame displacement offset.
        % Supply angular acceleration from observer dynamics, not gyro differences.
            arguments
                acceleration (:,2) double {mustBeReal,mustBeFinite}
                yawRate (:,1) double {mustBeReal,mustBeFinite}
                yawAcceleration (:,1) double {mustBeReal,mustBeFinite}
                offset (2,1) double {mustBeReal,mustBeFinite}
            end
            assert(size(acceleration,1)==numel(yawRate) && numel(yawRate)==numel(yawAcceleration), ...
                'VehicleLocalization:InvalidAccelerationTransport','Inputs must share a clock.');
            acceleration=acceleration+[-offset(2)*yawAcceleration-offset(1)*yawRate.^2, ...
                offset(1)*yawAcceleration-offset(2)*yawRate.^2];
        end

        function [rotation,state,diagnostic]=updateLidarImuTilt(sample,speed,state,cfg)
        % updateLidarImuTilt One causal six-axis IMU update; no pose/reference input.
        % specificForce and angularVelocity are columns in stored point axes. time
        % is native IMU time. speed is a currently available wheel measurement.
        % Only stationary measurements initialize/update gyro bias. The gravity
        % direction is propagated on the unit sphere and corrected by specific force
        % minus the planar wheel-acceleration estimate. No yaw is observed/injected.
            if nargin<4,cfg=lidarImuTiltConfig();end
            f=sample.specificForce(:);w=sample.angularVelocity(:);t=sample.time;
            assert(numel(f)==3 && numel(w)==3 && all(isfinite([t;f;w;speed])), ...
                'VehicleLocalization:InvalidTiltImu','Require finite six-axis IMU and wheel speed.');
            stationary=abs(speed)<cfg.stationarySpeedMps && norm(w)<cfg.stationaryGyroRadps;
            if isempty(state)
                assert(stationary && norm(f)>cfg.gravityMps2/2, ...
                    'VehicleLocalization:TiltAlignmentRequired','Start with stationary six-axis IMU and measured wheel speed.');
                state=struct('time',t,'up',f/norm(f),'gyroBias',w,'biasCount',1, ...
                    'stationarySeconds',0,'speed',speed,'initialized',false);
                acceleration=0;
            else
                dt=t-state.time;
                assert(dt>0 && dt<=cfg.maximumImuStepSeconds, ...
                    'VehicleLocalization:TiltImuGap','IMU timestamps must increase without an excessive gap.');
                filtered=state.speed+(1-exp(-dt/cfg.speedTimeSeconds))*(speed-state.speed);
                state.speed=filtered;
                % Derivative of the low-pass state: tau*vDot = wheelSpeed-v.
                acceleration=(speed-state.speed)/cfg.speedTimeSeconds;
                if stationary
                    state.biasCount=state.biasCount+1;
                    state.gyroBias=state.gyroBias+(w-state.gyroBias)/state.biasCount;
                    state.stationarySeconds=state.stationarySeconds+dt;
                end
                angular=w-state.gyroBias;angle=norm(angular)*dt;
                if angle>0
                    axis=-angular/norm(angular);u=state.up;
                    state.up=u*cos(angle)+cross(axis,u)*sin(angle)+axis*dot(axis,u)*(1-cos(angle));
                end
                state.time=t;
                state.initialized=state.stationarySeconds>=cfg.minimumAlignmentSeconds;
            end
            angular=w-state.gyroBias;
            gravity=f-[acceleration;state.speed*angular(3);0];
            accepted=abs(norm(gravity)-cfg.gravityMps2)<=cfg.maximumGravityNormErrorMps2;
            if accepted
                measured=gravity/norm(gravity);
                if stationary && ~state.initialized
                    alpha=1/state.biasCount;
                elseif exist('dt','var')
                    alpha=1-exp(-dt/cfg.correctionTimeSeconds);
                else
                    alpha=0;
                end
                state.up=state.up+alpha*(measured-state.up);state.up=state.up/norm(state.up);
            end
            roll=atan2(state.up(2),state.up(3));pitch=atan2(-state.up(1),hypot(state.up(2),state.up(3)));
            cr=cos(roll);sr=sin(roll);cp=cos(pitch);sp=sin(pitch);
            rotation=[cp,sp*sr,sp*cr;0,cr,-sr;-sp,cp*sr,cp*cr];
            diagnostic=struct('roll',roll,'pitch',pitch,'aligned',state.initialized, ...
                'gravityAccepted',accepted,'gravityNormMps2',norm(gravity),'gyroBias',state.gyroBias, ...
                'longitudinalAcceleration',acceleration,'accelerationSource',"speedFilterDynamics");
        end

        function assertSensorOnlyLidarTilt(tilt)
        % assertSensorOnlyLidarTilt Reject legacy caches carrying reference-derived tilt.
            assert(isstruct(tilt) && all(isfield(tilt, ...
                {'schemaVersion','source','referencePoseUsed','causal','configuration'})) && ...
                tilt.schemaVersion==1 && ~tilt.referencePoseUsed && tilt.causal && ...
                isfield(tilt.configuration,'accelerationSource') && ...
                string(tilt.configuration.accelerationSource)=="speedFilterDynamics" && ...
                ismember(string(tilt.source),["front-ouster-raw-imu","disabled"]), ...
                'VehicleLocalization:ReferenceTiltCache','Regenerate tilt using current sensor-only filter dynamics; legacy caches are not allowed.');
        end

        function [calibration, report] = fitLidarPitchCalibration(featureData, options)
        % fitLidarPitchCalibration: Offline pitch-only frame increment from static features.
        % Compare the first frame with later frames using fixed nearest-XY pairs.
        % Fit one rotation about body Y by minimizing squared per-frame median Z
        % residuals, with equal frame weight. This is a dataset calibration candidate,
        % not a six-axis extrinsic solution or an online localization state. Recorded
        % pose error and mounting error cannot be separated by this fit alone.
            arguments
                featureData (1,1) struct
                options.FeatureName (1,1) string = "curb"
                options.Identifier (1,1) string = "offlinePitchCandidate"
                options.MaximumPairDistance (1,1) double {mustBePositive} = .3
                options.MaximumPitchDegrees (1,1) double {mustBePositive} = 8
                options.MinimumForwardTravel (1,1) double {mustBePositive} = 1
                options.MaximumHeadingChangeDegrees (1,1) double {mustBePositive} = 5
            end
            if isfield(featureData,'frameCalibration')
                existing=validateLidarFrameCalibration(featureData.frameCalibration);
                assert(norm(existing.rotation-eye(3),'fro')<1e-10 && norm(existing.translation)<1e-10, ...
                    'VehicleLocalization:CalibrationAlreadyApplied','Fit from identity-calibrated observations.');
            end
            feature=find(string(featureData.featureNames)==options.FeatureName,1);
            assert(~isempty(feature),'Requested calibration feature is absent.');
            poses=featureData.framePoseTable;
            [p0,r0]=calibrationPoseGeometry(poses(1,:));
            reference=featureData.pointsByFeatureFrame{feature,1};
            pairs=cell(0,1); pairFrames=zeros(0,1); travels=zeros(0,1); counts=zeros(0,1);
            for j=2:height(poses)
                [position,rotation]=calibrationPoseGeometry(poses(j,:));
                travel=(position-p0)*r0;
                heading=acos(max(-1,min(1,dot(r0(:,1),rotation(:,1)))));
                points=featureData.pointsByFeatureFrame{feature,j};
                if isempty(reference) || isempty(points) || abs(travel(1))<options.MinimumForwardTravel || ...
                        heading>deg2rad(options.MaximumHeadingChangeDegrees), continue; end
                % Chunked search needs no Statistics and Machine Learning Toolbox.
                index=zeros(size(reference,1),1); distance=inf(size(index));
                for first=1:256:size(reference,1)
                    selection=first:min(first+255,size(reference,1));
                    [distance(selection),index(selection)]=min( ...
                        (reference(selection,1)-points(:,1).').^2+(reference(selection,2)-points(:,2).').^2,[],2);
                end
                keep=distance<options.MaximumPairDistance^2;
                if nnz(keep)<10, continue; end
                pair=struct('reference',(reference(keep,:)-p0)*r0,'moving',(points(index(keep),:)-position)*rotation, ...
                    'referenceRotation',r0,'movingRotation',rotation,'heightDifference',position(3)-p0(3));
                pairs{end+1,1}=pair; %#ok<AGROW>
                pairFrames(end+1,1)=featureData.frameIndices(j); %#ok<AGROW>
                travels(end+1,1)=travel(1); counts(end+1,1)=nnz(keep); %#ok<AGROW>
            end
            assert(numel(pairs)>=3,'VehicleLocalization:InsufficientCalibrationExcitation', ...
                'Need at least three translated, overlapping frame pairs with similar headings.');
            bound=deg2rad(options.MaximumPitchDegrees);
            objective=@(angle) mean(calibrationHeightResidual(pairs,angle).^2);
            angle=fminbnd(objective,-bound,bound,optimset('TolX',1e-9,'Display','off'));
            assert(abs(angle)<.99*bound,'VehicleLocalization:CalibrationSearchBoundary', ...
                'Pitch estimate reached its allowed range; inspect frame and pose conventions.');
            calibration=lidarFrameCalibrationConfig();
            calibration.rotation=calibrationPitchRotation(angle); calibration.identifier=options.Identifier;
            before=calibrationHeightResidual(pairs,0); after=calibrationHeightResidual(pairs,angle);
            report=struct('pitchIncrementDegrees',-rad2deg(angle),'fittedAngleDegrees',rad2deg(angle), ...
                'referenceFrame',featureData.frameIndices(1),'feature',options.FeatureName, ...
                'parametersEstimated',"pitchOnly",'translationEstimated',false,'onlineState',"X,Y,psi", ...
                'rmsFrameMedianBeforeM',sqrt(mean(before.^2)),'rmsFrameMedianAfterM',sqrt(mean(after.^2)), ...
                'interpretation',"Offline calibration candidate; requires validation on frames not used in fitting.");
            report.pairs=table(pairFrames,travels,counts,before,after, ...
                'VariableNames',{'mapFrame','forwardTravelM','pairCount','medianBeforeM','medianAfterM'});
        end

        function [calibration,report]=fitLidarTranslationCalibration(queryPoses,fixedPoses,matchedPoses,options)
        % fitLidarTranslationCalibration Estimate a planar stored-to-reference offset.
        % matchedPoses registers an unshifted query to an unshifted fixed-frame cloud
        % projected using fixedPoses. All poses are [map X, map Y, yaw radians].
        % Pair selection/registration is offline; no evaluation pose is used online.
        % Planar motion does not identify vertical translation or mounting rotation.
            arguments
                queryPoses (:,3) double {mustBeFinite,mustBeReal}
                fixedPoses (:,3) double {mustBeFinite,mustBeReal}
                matchedPoses (:,3) double {mustBeFinite,mustBeReal}
                options.HuberScaleM (1,1) double {mustBePositive}=.10
                options.MinimumPairs (1,1) double {mustBeInteger,mustBePositive}=8
                options.MinimumAngularExcitation (1,1) double {mustBePositive}=.08
            end
            n=size(queryPoses,1);
            assert(isequal(size(queryPoses),size(fixedPoses),size(matchedPoses)) && n>=options.MinimumPairs, ...
                'VehicleLocalization:InsufficientCalibrationPairs','Expected matching arrays with sufficient pairs.');
            A=zeros(2*n,2);delta=reshape((matchedPoses(:,1:2)-queryPoses(:,1:2)).',[],1);
            for k=1:n
                A(2*k-1:2*k,:)=calibrationRotation(queryPoses(k,3))-calibrationRotation(fixedPoses(k,3));
            end
            singular=svd(A);
            assert(min(singular)/sqrt(n)>=options.MinimumAngularExcitation, ...
                'VehicleLocalization:InsufficientCalibrationExcitation','Turning motion is required to estimate the offset.');
            offset=A\delta;
            for k=1:20
                residual=reshape(A*offset-delta,2,[]).';
                weight=min(1,options.HuberScaleM./max(vecnorm(residual,2,2),eps));
                rootWeight=repelem(sqrt(weight),2);
                offset=(A.*rootWeight)\(delta.*rootWeight);
            end
            calibration=lidarFrameCalibrationConfig();
            calibration.translation=[offset.',0];calibration.identifier="offlinePlanarReferencePointFit";
            errors=reshape(A*offset-delta,2,[]).';
            report=struct('pairs',n,'translationXYM',offset.','rotationEstimated',false,'verticalTranslationEstimated',false, ...
                'normalizedSingularValues',singular.'/sqrt(n),'huberScaleM',options.HuberScaleM, ...
                'beforeRmseM',sqrt(mean(sum(reshape(delta,2,[]).^2,1))), ...
                'afterRmseM',sqrt(mean(sum(errors.^2,2))),'pairResidualM',vecnorm(errors,2,2), ...
                'interpretation',"Effective stored-axis to recorded-INS-reference translation; not a surveyed mounting position");
        end

        %% Recorded pose transforms
        function [pose, tiltRotation, heightTranslation] = poseRowToPlanarPose(row)
        % poseRowToPlanarPose Split the selected mapping pose into SE(2) and tilt.
        % Uses exactly the transform consumed by registerPointsToGlobalFrame.
        % R_global = R_yaw * tiltRotation. Height is external mapping metadata.
            [rotation,translation]=localizationSupport.poseRowToRigidTransform(row);
            yaw=atan2(rotation(2,1),rotation(1,1));
            r=[cos(yaw),-sin(yaw),0;sin(yaw),cos(yaw),0;0,0,1];
            tiltRotation=r.'*rotation;
            pose=[translation(1:2),yaw];
            heightTranslation=translation(3);
        end

        function [rotation,translation] = poseRowToRigidTransform(row)
        % Convert the synchronized map pose at one LiDAR acquisition to SE(3).
            assert(height(row)==1,'VehicleLocalization:PoseRow','Exactly one pose row is required.');
            fields=["pose_x_m","pose_y_m","pose_z_m","pose_qw","pose_qx","pose_qy","pose_qz"];
            assert(all(ismember(fields,string(row.Properties.VariableNames))), ...
                'VehicleLocalization:IncompletePose','Require XYZ translation and a unit-or-normalizable quaternion.');
            values=double(row{1,cellstr(fields)});
            assert(all(isfinite(values)),'VehicleLocalization:InvalidPose','The map pose must be finite.');
            translation=values(1:3);q=values(4:7);
            assert(norm(q)>0,'VehicleLocalization:InvalidPose','Quaternion must be nonzero.');
            q=q/norm(q);w=q(1);x=q(2);y=q(3);z=q(4);
            rotation=[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w); ...
                2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w); ...
                2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)];
        end

        %% Wheel velocity
        function estimate = estimateWheelLongitudinalSpeed(data,cfg)
        % estimateWheelLongitudinalSpeed Fuse four wheel rates on a causal time grid.
        % Motion fields: time, steeringAngle, yawRate, longitudinalAcceleration.
        % wheels.time and wheels.angularVelocity (FL, FR, RL, RR; rad/s) are native
        % packets. NaN wheels are unavailable. No reference, GNSS, or twist is read.
        % Geometry projects rolling speed onto the body x axis, assuming small tire
        % lateral slip. A finite wheel-spread gate cannot detect common-mode slip.
            arguments
                data (1,1) struct
                cfg (1,1) struct = wheelSpeedObserverConfig()
            end
            t=data.time(:);wt=data.wheels.time(:);w=data.wheels.angularVelocity;
            assert(numel(t)>=2 && all(isfinite(t)) && all(diff(t)>0) && ...
                all(isfinite(wt)) && all(diff(wt)>0) && size(w,1)==numel(wt) && size(w,2)==4, ...
                'VehicleLocalization:InvalidWheelInput','Require increasing times and four wheel columns.');
            for field=["steeringAngle","yawRate","longitudinalAcceleration"]
                assert(numel(data.(field))==numel(t) && all(isfinite(data.(field))), ...
                    'VehicleLocalization:InvalidWheelInput','Require aligned finite motion.');
            end
            settings=[cfg.wheelbase,cfg.frontTrack,cfg.rearTrack,cfg.rearCgDistance,cfg.filterTimeConstant, ...
                cfg.maximumWheelAge,cfg.consensusThreshold,cfg.maximumWheelRate,cfg.maximumSteeringAngle, ...
                cfg.stationaryWheelRate,cfg.stationaryYawRate];
            assert(isequal(size(cfg.effectiveRadius),[1,4]) && all(isfinite(cfg.effectiveRadius)) && all(cfg.effectiveRadius>0) && ...
                isequal(size(cfg.lagCompensation),[1,4]) && all(isfinite(cfg.lagCompensation)) && all(cfg.lagCompensation>=0) && ...
                all(isfinite(settings)) && all(settings>=0) && isscalar(cfg.initialSpeed) && ...
                cfg.wheelbase>0 && cfg.frontTrack>0 && cfg.rearTrack>0 && cfg.rearCgDistance>=0 && ...
                cfg.filterTimeConstant>0 && cfg.maximumWheelAge>0 && cfg.consensusThreshold>0 && ...
                cfg.maximumWheelRate>0 && cfg.maximumSteeringAngle>0 && cfg.maximumSteeringAngle<pi/2, ...
                'VehicleLocalization:InvalidWheelConfig','Invalid wheel observer configuration.');
            pre=find(wt<=t(1),1,'last');
            if isempty(pre) || t(1)-wt(pre)>cfg.maximumWheelAge
                assert(isfinite(cfg.initialSpeed),'VehicleLocalization:WheelInitialization', ...
                    'Supply an explicit initial speed when no recent wheel packet exists.');
                pre=find(wt>t(1),1);if isempty(pre),pre=numel(wt)+1;end
            end
            cuts=unique([t;wt(wt>t(1) & wt<=t(end))]);
            n=numel(t);vout=nan(n,1);valid=false(n,1);counts=zeros(n,1);spread=nan(n,1);
            rejected=false(n,4);age=nan(n,1);raw=nan(n,4);
            y=[cfg.frontTrack,-cfg.frontTrack,cfg.rearTrack,-cfg.rearTrack]/2;
            v=cfg.initialSpeed;lastAccepted=-Inf;lastPacket=-Inf;lastWheel=zeros(1,4);lastCount=0;stationary=false;
            lastReject=false(1,4);lastSpread=NaN;ih=1;iw=pre;io=1;
            for k=1:numel(cuts)
                now=cuts(k);
                while ih<numel(t) && t(ih+1)<=now,ih=ih+1;end
                r=data.yawRate(ih);a=data.longitudinalAcceleration(ih)+cfg.rearCgDistance*r^2;
                delta=data.steeringAngle(ih);
                assert(abs(delta)<=cfg.maximumSteeringAngle, ...
                    'VehicleLocalization:InvalidWheelInput','Steering exceeds the wheel geometry envelope.');
                while iw<=numel(wt) && wt(iw)<=now
                    angle=[atan2(cfg.wheelbase*tan(delta),cfg.wheelbase-y(1:2)*tan(delta)),0,0];
                    available=isfinite(w(iw,:)) & abs(w(iw,:))<=cfg.maximumWheelRate;
                    candidate=w(iw,:).*cfg.effectiveRadius.*cos(angle)+r*y+cfg.lagCompensation*a;
                    stationary=all(available) && all(abs(w(iw,:))<=cfg.stationaryWheelRate) && abs(r)<=cfg.stationaryYawRate;
                    if stationary,candidate(:)=0;end
                    selected=available;
                    if nnz(selected)>=3
                        center=median(candidate(selected));
                        selected=selected & abs(candidate-center)<=cfg.consensusThreshold;
                    end
                    if nnz(selected)==2 && ...
                            max(candidate(selected))-min(candidate(selected))>2*cfg.consensusThreshold
                        selected(:)=false;
                    end
                    lastCount=nnz(selected);lastReject=~selected;lastWheel=candidate;
                    if lastCount>=2
                        measurement=mean(candidate(selected));
                        if wt(iw)<now && ~stationary,measurement=measurement+a*(now-wt(iw));end
                        lastSpread=max(candidate(selected))-min(candidate(selected));
                        if ~isfinite(v) || stationary
                            v=measurement;
                        else
                            dt=min(now-lastPacket,cfg.maximumWheelAge);
                            gain=-expm1(-dt/cfg.filterTimeConstant);
                            v=v+gain*(measurement-v);
                        end
                        lastAccepted=wt(iw);
                    end
                    lastPacket=wt(iw);iw=iw+1;
                end
                if io<=n && now==t(io)
                    vout(io)=v;valid(io)=isfinite(v) && now-lastAccepted<=cfg.maximumWheelAge;
                    counts(io)=lastCount;spread(io)=lastSpread;rejected(io,:)=lastReject;
                    age(io)=now-lastAccepted;raw(io,:)=lastWheel;io=io+1;
                end
                if k<numel(cuts) && ~(stationary && now-lastAccepted<=cfg.maximumWheelAge)
                    v=v+a*(cuts(k+1)-now);
                end
            end
            estimate=struct('time',t,'longitudinalSpeed',vout,'valid',valid, ...
                'acceptedWheelCount',counts,'rejectedWheels',rejected,'wheelSpread',spread, ...
                'sourceAge',age,'wheelCandidates',raw,'config',cfg, ...
                'referenceUsedAtRuntime',false,'commonModeSlipObservable',false);
        end

        %% Causal source windows
        function [cloud,history,details,confirmedCurrent]=updateLocalizationSourceWindow(current,timestamp,motionPose,history,cfg,motionSegment)
        % Transport original semantic returns into the newest vehicle frame.
        % motionPose is cumulative [x (m), y (m), yaw (rad)] from independent
        % odometry. Segment zero withdraws transport and clears all past support.
            if nargin<5, cfg=localizationSourceWindowConfig(); end
            if nargin<6, motionSegment=1; end
            validateWindowInput(current,timestamp,motionPose,cfg,motionSegment);
            if nargin<4 || isempty(history)
                history=struct('time',zeros(0,1),'motion',zeros(0,3),'scans',{{}}, ...
                    'lastTime',-Inf,'segment',motionSegment);
            end
            assert(timestamp>history.lastTime,'VehicleLocalization:NonmonotonicWindowTime', ...
                'Reset the source window before rewinding time.');
            history.lastTime=timestamp;
            valid=motionSegment>0;
            keep=find(valid & history.segment==motionSegment & history.time>=timestamp-cfg.maximumAgeSeconds);
            keep=keep(max(1,end-cfg.maximumFrames+2):end);
            history.segment=motionSegment;
            history.time=history.time(keep,:);
            history.motion=history.motion(keep,:);
            history.scans=history.scans(keep,:);
            if ~isempty(keep)
                previous=history.scans{end}.grid;
                localizationSupport.validateRegistrationCalibration(current.grid,previous);
                assert(isequal(current.grid.semanticNames(:),previous.semanticNames(:)), ...
                    'VehicleLocalization:WindowClassMismatch','Reset the window before changing class IDs.');
            end
            if ~valid, motionPose=zeros(1,3); end
            history.scans{end+1,1}=current;
            history.motion(end+1,:)=double(motionPose(:).');
            history.time(end+1,1)=timestamp;
            [points,inputCount]=alignSemanticReturns(history,cfg);
            [cloud,confirmedCurrent]=fitSemanticReturnCloud(points,current,cfg,valid);
            confirmedCurrent.acquisitionTime=timestamp;
            confirmedCurrent.observationScope="confirmedCurrentAcquisition";
            n=numel(history.time);
            details=struct('frameCount',n,'oldestTimestamp',history.time(1), ...
                'newestTimestamp',timestamp,'spanSeconds',timestamp-history.time(1), ...
                'componentCount',cloud.components.numComponents,'motionSegment',motionSegment, ...
                'historyTransportApplied',n>1,'inputReturnCount',inputCount, ...
                'retainedReturnCount',size(points.xyz,1),'currentReturnCount',size(current.xyz,1), ...
                'retainedCurrentReturnCount',nnz(points.frame==n),'informationCalibrated',false);
            if ~valid
                confirmedCurrent.observationScope="currentAcquisitionWithoutMotion";
                history.scans=cell(0,1);
                history.time=zeros(0,1);
                history.motion=zeros(0,3);
            end
        end

    end
end

function S=geometryMomentMatch(covariance,means,mu,w)
% Weighted within-plus-between scatter about mu over the leading dimensions.
    d=size(covariance,1);S=zeros(d);
    for k=1:numel(w)
        delta=(means(k,1:d)-mu(1:d)).';S=S+w(k)*(covariance(:,:,k)+delta*delta.');
    end
    S=S/sum(w);S=(S+S.')/2;
end

% Sensor tilt and extrinsic calibration: local helpers
function residual=calibrationHeightResidual(pairs,angle)
    correction=calibrationPitchRotation(angle); residual=zeros(numel(pairs),1);
    for j=1:numel(pairs)
        p=pairs{j};
        difference=p.moving*correction.'*p.movingRotation(3,:).'- ...
            p.reference*correction.'*p.referenceRotation(3,:).'+p.heightDifference;
        residual(j)=median(difference);
    end
end

function rotation=calibrationPitchRotation(angle)
    rotation=[cos(angle) 0 -sin(angle);0 1 0;sin(angle) 0 cos(angle)];
end

function [position,rotation]=calibrationPoseGeometry(row)
    [pose,tilt,z]=localizationSupport.poseRowToPlanarPose(row);
    yaw=[cos(pose(3)) -sin(pose(3)) 0;sin(pose(3)) cos(pose(3)) 0;0 0 1];
    position=[pose(1:2),z]; rotation=yaw*tilt;
end

function R=calibrationRotation(yaw)
    R=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
end

function gram=regionalMotionGram(inputs)
% A single row in each block bounds the remainder for every motion mask.
    theta=inputs.theta;
    speed=[inputs.iss.maximumSpeed/theta;inputs.iss.maximumAcceleration/theta^2];
    gram=observerInternal.motionBudgetGram([true,false,true,false],speed,theta,inputs.headingRadiusRad);
end

function validateWindowInput(scan,time,pose,cfg,segment)
    assert(isscalar(segment) && isfinite(segment) && segment>=0 && fix(segment)==segment, ...
        'VehicleLocalization:InvalidMotionSegment','Require a nonnegative integer motion segment.');
    assert(isscalar(time) && isfinite(time) && isreal(time), ...
        'VehicleLocalization:InvalidWindowTime','Require a finite acquisition timestamp.');
    assert(segment==0 || (numel(pose)==3 && isreal(pose) && all(isfinite(pose(:)))), ...
        'VehicleLocalization:InvalidWindowMotion','Require cumulative planar odometry.');
    bounds=[cfg.maximumFrames,cfg.maximumAgeSeconds,cfg.supportPitchM, ...
        cfg.translationStdMPerSqrtSecond,cfg.yawStdRadPerSqrtSecond];
    assert(numel(bounds)==5 && isreal(bounds) && all(isfinite(bounds)) && all(bounds>=0) && ...
        cfg.maximumFrames>=2 && cfg.maximumFrames==fix(cfg.maximumFrames) && cfg.supportPitchM>0, ...
        'VehicleLocalization:InvalidWindowConfiguration','Invalid source-window bounds.');
    assert(~isfield(scan,'components'),'VehicleLocalization:AlreadyStackedSource', ...
        'Supply measured returns from perceiveSemanticReturns before Gaussian fitting.');
    assert(all(isfield(scan,{'xyz','semanticId','probability','grid','curbBoundary'})), ...
        'VehicleLocalization:InvalidSemanticReturns','Incomplete semantic scan.');
    n=size(scan.xyz,1);
    assert(isequal(size(scan.xyz),[n 3]) && isreal(scan.xyz) && all(isfinite(scan.xyz),'all') && ...
        isequal(size(scan.semanticId),[n 1]) && all(ismember(scan.semanticId,1:numel(scan.grid.semanticNames))) && ...
        isequal(size(scan.probability),[n 1]) && all(scan.probability>0 & scan.probability<=1), ...
        'VehicleLocalization:InvalidSemanticReturns','Require finite XYZ, class IDs and positive evidence per return.');
    validateLidarFrameCalibration(scan.grid.frameCalibration);
end
