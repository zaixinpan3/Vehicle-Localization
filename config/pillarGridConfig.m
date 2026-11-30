function cfg = pillarGridConfig(executionMode, ~)
% Common 0.3 m XY lattice for feature extraction and Gaussian aggregation.
    if nargin < 1, executionMode = "coarseProbabilityCloud"; end
    executionMode = string(executionMode);
    assert(isscalar(executionMode) && any(executionMode == ["coarseProbabilityCloud", "offline"]), ...
        "perception:InvalidExecutionMode", "Use coarseProbabilityCloud or offline.");
    voxelSize = [0.3 0.3]; gridDims = [334 334];
    cfg = struct('executionMode', executionMode, 'voxelSize', voxelSize, 'gridDims', gridDims, ...
        'latticeOffset', [0.1 0.1], 'exclusionHalfSize', 3.0, 'minRange', 0, 'maxRange', Inf);
end
