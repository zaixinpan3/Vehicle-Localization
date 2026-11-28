function cfg=overlapGradientConfig()
% Planar feature preparation for the bidirectional LiDAR feedback.
% Both matching directions use the uniform density of this same local crop.
    geometry=semanticGeometryConfig();
    cfg=struct('localMapRadius',geometry.localMapRadius,'geometry',geometry);
end
