function cfg=overlapGradientConfig(score)
% Planar feature preparation for the scan-to-map LiDAR feedback.
    arguments
        score (1,1) string {mustBeMember(score,["calibratedLog","fieldCorrelation"])}="calibratedLog"
    end
    geometry=semanticGeometryConfig();
    cfg=struct('localMapRadius',geometry.localMapRadius,'geometry',geometry,'score',score);
end
