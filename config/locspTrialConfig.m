function trial = locspTrialConfig(antennaOffset)
% LOCSP Zoe, single Septentrio receiver, base_link and recorded packet clock.
    arguments
        antennaOffset (1,3) double {mustBeFinite}
    end
    cal=jsondecode(fileread(fullfile(fileparts(mfilename("fullpath")),"locspCalibration.json")));
    lateral=lateralObserverConfig();lateral.vehicle=zoeDevelopmentVehicle();
    lateral.vehicleParameterProvenance=struct('identity',"LOCSP Renault Zoe", ...
        'model',"Zoe brochure mass and axle loads, rectangular inertia and assumed axle stiffness");
    lateral.sensorParameterProvenance=struct('scope',"OS3D and CAN at the LOCSP base_link approximation");
    lateral.outputPoint=struct('identifier',"LOCSP base_link assumed near CG",'forwardOffsetM',0);
    lateral.synthesis.measurementErrorScale=[.25;.02];
    lateral.simulation.yawRateNoiseStd=.01;lateral.simulation.lateralAccelerationNoiseStd=.05;
    cfg=mncavFullObserverConfig();cfg.kind="locsp-known-map";
    cfg.gnss.outputPoint=struct('bodyOffset',antennaOffset(1:2).','bodyCovariance',zeros(2), ...
        'headingStdRad',0,'identifier',"LOCSP antenne_frame relative to base_link");
    cfg.gnss.positionStdM=cal.positionStdM;
    cfg.synchronization.gnssMaximumBracket=1.15;
    trial=struct('lateral',lateral,'global',cfg);
end
