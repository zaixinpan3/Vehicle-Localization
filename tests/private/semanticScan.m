function scan = semanticScan(xyz,ids,probability)
% Synthetic leveled returns. One-metre cells are centred at integer coordinates.
    if nargin<2, ids=2*ones(size(xyz,1),1); end
    if nargin<3, probability=ones(size(xyz,1),1); end
    grid=coarseSemanticProbabilityCloudConfig();
    grid.resolution=1;
    grid.xMin=-50.5; grid.yMin=-50.5;
    grid.xMax=50.5; grid.yMax=50.5;
    scan=struct('xyz',xyz,'semanticId',ids,'probability',probability, ...
        'grid',grid,'curbBoundary',curbBoundaryGeometryConfig());
end
