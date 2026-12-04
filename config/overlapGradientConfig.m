function cfg=overlapGradientConfig()
% Planar feature preparation for the scan-to-map LiDAR feedback.
    geometry=semanticGeometryConfig();
    cfg=struct('localMapRadius',geometry.localMapRadius,'geometry',geometry);
end
