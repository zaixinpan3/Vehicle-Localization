function estimate=run(data,cfg,options)
% Validate observer dynamics against a prescribed synthetic quadratic cost.
    arguments
        data (1,1) struct
        cfg (1,1) struct
        options.LateralInputs (1,1) struct=struct()
    end
    if ~isfield(data,'lidar')
        estimate=runFullLocalizationObserver(data,cfg,LateralInputs=options.LateralInputs);
        return
    end
    assert(~isfield(data,'lidarOverlap'),'VehicleLocalization:AmbiguousLidarInput','Supply one test source.');
    source=syntheticSource(data.lidar,data.highRate.time(:));
    lidar=struct('name',"syntheticQuadratic",'valid',source.valid, ...
        'evaluate',@(k,pose)quadraticPacket(source,k,pose));
    estimate=observerInternal.integrate(rmfield(data,'lidar'),cfg,options.LateralInputs,lidar);
end

function [packet,native,heat]=quadraticPacket(source,k,predicted)
    native=[];heat=[];
    if isfield(source,'evaluateGradient')
        packet=source.evaluateGradient(k,predicted);
    else
        r=predicted-source.values(k,:).';
        r(3)=atan2(sin(r(3)),cos(r(3)));
        gram=source.information(:,:,k);
        packet=struct('gradient',gram*r,'gram',gram,'linearizationPose',predicted);
    end
    packet.sharedClasses=strings(1,0);
end

function s=syntheticSource(a,t)
    n=numel(t);
    assert(isfield(a,'delay') && isequal(a.delay,0),'VehicleLocalization:FullZeroDelayRequired','Declare zero perception delay.');
    assert(isequal(a.time(:),t),'VehicleLocalization:SynchronousInputsRequired','Source clocks must equal the localization clock.');
    assert(isequal(size(a.pose),[n,3]) && numel(a.valid)==n && ...
        all(ismember(a.valid,[0,1])) && size(a.information,1)==3 && size(a.information,2)==3 && size(a.information,3)==n, ...
        'VehicleLocalization:InvalidFullSource','Invalid synchronized source dimensions.');
    s.valid=logical(a.valid(:));s.values=a.pose;s.information=a.information;
    if isfield(a,'evaluateGradient')
        assert(isa(a.evaluateGradient,'function_handle'),'VehicleLocalization:InvalidLidarGradient', ...
            'evaluateGradient must be a function handle.');
        s.evaluateGradient=a.evaluateGradient;
    end
    for k=find(s.valid).'
        I=s.information(:,:,k);
        assert(isreal(s.values(k,:)) && all(isfinite(s.values(k,:))) && isreal(I) && all(isfinite(I),'all') && ...
            norm(I-I.','fro')<=1e-10*max(1,norm(I,'fro')), ...
            'VehicleLocalization:InvalidFullSource','Valid frames require finite symmetric information.');
        validSpectrum=min(eig((I+I.')/2))>=-1e-10*max(1,norm(I,2));
        assert(validSpectrum, ...
            'VehicleLocalization:InvalidFullSource','Synthetic information must be positive semidefinite.');
    end
end
