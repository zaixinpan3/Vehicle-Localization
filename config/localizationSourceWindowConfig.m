function cfg = localizationSourceWindowConfig()
% Causal scan window. The support pitch matches the detector's horizontal pillars.
% Short-horizon odometry diffusion rates are engineering assumptions, in
% metres and radians per square-root second. They are not sensor calibrations.
    pillars = pillarGridConfig();
    cfg = struct('maximumFrames',5,'maximumAgeSeconds',0.45, ...
        'supportPitchM',pillars.voxelSize(1), ...
        'translationStdMPerSqrtSecond',0.15,'yawStdRadPerSqrtSecond',deg2rad(0.5));
end
