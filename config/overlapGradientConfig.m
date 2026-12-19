function cfg=overlapGradientConfig(options)
% Planar feature preparation for the scan-to-map LiDAR feedback.
% Fusion="directional" enables the experimental mass-weighted product
% and its scan-field metric for both continuation and the implicit update.
    arguments
        options.Fusion (1,1) string {mustBeMember(options.Fusion,["mean","directional"])}="mean"
    end
    geometry=semanticGeometryConfig();
    cfg=struct('localMapRadius',geometry.localMapRadius,'geometry',geometry,'fusion',options.Fusion);
end
