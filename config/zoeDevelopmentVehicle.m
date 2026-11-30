function vehicle=zoeDevelopmentVehicle()
% Renault Zoe brochure mass and geometry with declared transfer-model priors.
% Loaded mass, yaw inertia and axle stiffness are unmeasured on both research cars.
    mass=1468;wheelbase=2.588;frontLoad=871/1468;
    vehicle=struct('mass',mass,'lf',wheelbase*(1-frontLoad), ...
        'lr',wheelbase*frontLoad,'yawInertia',mass*(4.084^2+1.730^2)/12, ...
        'frontCorneringStiffness',60000,'rearCorneringStiffness',60000);
end
