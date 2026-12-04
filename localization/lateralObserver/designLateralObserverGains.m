function design = designLateralObserverGains(cfg)
% designLateralObserverGains Synthesize column-separated affine lateral gains.
% Measurements are [Vx*ay; r], with known steering feedthrough subtracted.
% Schedule P(v) independently of Y(v) = X*L(v), with a common invertible X.
% The acceleration column is X^(-1)*G/v, jointly optimized for noise and process error.
% The yaw column remains affine in v and is synthesized jointly with P.
% Eight coupled LMIs use v*(1/v)=1 only on the physical curve, including
% the affine noise extension at auxiliary vertices and the derivative Pdot.
% Each LMI is 8-by-8 for the linear LPV model with process disturbances.
    if nargin < 1 || isempty(cfg)
        cfg = lateralObserverConfig();
    end
    assert(exist("sdpvar", "file") == 2, ...
        "YALMIP must be on the MATLAB path before synthesizing the lateral observer gains.");
    validateConfiguration(cfg);
    sigma = double(cfg.synthesis.measurementErrorScale(:));
    model = lateralObserverSupport.lateralBicycleModel(cfg.vehicle);
    polytope = lateralObserverSupport.buildSchedulingPolytope(cfg.scheduling.speedRange);
    domain = lateralObserverSupport.buildCertificateDomain(model, polytope, cfg.scheduling.speedRateRange);
    options = sdpsettings('solver', char(string(cfg.synthesis.solver)), ...
        'verbose', double(cfg.synthesis.verbose), 'dualize', double(cfg.synthesis.dualize));

    variables = synthesisVariables();
    gainSquared = sdpvar(1, 1);
    [constraints, blocks] = certificateConstraints( ...
        variables, gainSquared, domain, model, sigma, cfg.synthesis);
    objective = gainSquared;
    diagnostics = optimize(constraints, objective, options);
    assert(diagnostics.problem == 0, ...
        "The column-affine expanded ISS synthesis failed: %s", diagnostics.info);
    optimalObjective = value(objective);
    maximumEigenvalue = max(cellfun(@(block) max(eig(value(block))), blocks));
    assert(isfinite(maximumEigenvalue) && maximumEigenvalue < 0, ...
        'VehicleLocalization:InvalidLateralCertificate', ...
        'The numerical solution fails an expanded inequality (maximum eigenvalue %.9g).', maximumEigenvalue);

    design = struct();
    design.model = model;
    design.polytope = polytope;
    design.certificateDomain = domain;
    design.certificateMethod = "column-affine-coupled-iss-v13";
    design.gainRecoveryMatrix = value(variables.X);
    design.gainBasis = struct('accelerationReciprocal', value(variables.basis.accelerationReciprocal), ...
        'yawConstant', value(variables.basis.yawConstant), 'yawSpeed', value(variables.basis.yawSpeed));
    % Bound ||d_rho|| / (|vx-vs| ||x||) when both speeds lie in the domain.
    % The spectral norm is convex in the scalar 1/(vx*vs).
    N1=design.gainRecoveryMatrix\design.gainBasis.accelerationReciprocal;
    reciprocal=model.A2-N1*model.C(1,:);
    design.schedulingMismatchGain=max(arrayfun(@(v) norm(model.A1-reciprocal/v^2,2),polytope.speedRange));
    design.vertexLyapunovMatrices = zeros(2, 2, 3);
    design.vertexY = zeros(2, 2, 3);
    design.vertexGains = zeros(2, 2, 3);
    design.vertexNoiseBounds = zeros(3,1);
    for idx = 1:3
        design.vertexLyapunovMatrices(:, :, idx) = value(variables.P{idx});
        design.vertexY(:, :, idx) = lateralObserverSupport.evaluateLateralGainBasis( ...
            design.gainBasis, polytope.vertices(:, idx));
        design.vertexGains(:, :, idx) = design.gainRecoveryMatrix\design.vertexY(:, :, idx);
        noise = [design.gainBasis.accelerationReciprocal, design.vertexY(:,2,idx)]*diag(sigma);
        design.vertexNoiseBounds(idx) = norm(design.gainRecoveryMatrix\noise,2);
    end
    design.decayRate = double(cfg.synthesis.decayRate);
    design.dilationTimeScale = double(cfg.synthesis.dilationTimeScale);
    design.normalizedInputSize = 4;
    design.processErrorScale = double(cfg.synthesis.processErrorScale(:));
    design.processDistribution = double(cfg.synthesis.processDistribution);
    design.measurementErrorScale = sigma;
    % Recovered input norms require no lower bound on Sym(X).
    design.uniformNoiseGainNormBound = max(design.vertexNoiseBounds);
    design.maxVertexGainNorm = max(arrayfun(@(idx) norm(design.vertexGains(:, :, idx)), 1:3));
    design.uniformGainNormBound = design.maxVertexGainNorm;
    design.maximumCertificateEigenvalue = maximumEigenvalue;
    design.metricUpperBound = max(arrayfun(@(idx) max(eig(design.vertexLyapunovMatrices(:, :, idx))), 1:3));
    design.optimalObjective = optimalObjective;
    design.issGainLimit = sqrt(max(value(gainSquared), 0));
    design.issGain = design.issGainLimit;
    design.errorBound = design.issGain/sqrt(2*design.decayRate);
    design.cfg = cfg;
    design.solverSolved = diagnostics.problem == 0;
    design.solverSeconds = diagnostics.solvertime;
    design.solverInfo = string(diagnostics.info);
end

function validateConfiguration(cfg)
% validateConfiguration Reject stale or inconsistent synthesis assumptions.
    assert(isfield(cfg.synthesis, 'processErrorScale'), ...
        'VehicleLocalization:InvalidProcessScale', ...
        'Specify two positive process reference scales before synthesis.');
    assert(isfield(cfg.synthesis, 'processDistribution') && ...
        isnumeric(cfg.synthesis.processDistribution) && ...
        isreal(cfg.synthesis.processDistribution) && ...
        isequal(size(cfg.synthesis.processDistribution), [2,2]) && ...
        all(isfinite(cfg.synthesis.processDistribution), 'all'), ...
        'VehicleLocalization:InvalidProcessDistribution', ...
        'Require a finite real 2-by-2 process distribution matrix E.');
    processScale = double(cfg.synthesis.processErrorScale(:));
    assert(numel(processScale) == 2 && all(isfinite(processScale)) && all(processScale > 0), ...
        'VehicleLocalization:InvalidProcessScale', ...
        'Require two positive process reference scales in [lateral acceleration; yaw acceleration] order.');
    sigma = double(cfg.synthesis.measurementErrorScale(:));
    assert(numel(sigma) == 2 && all(isfinite(sigma)) && all(sigma > 0), ...
        'VehicleLocalization:InvalidMeasurementErrorScale', ...
        'Require two positive physical error scales in [ay; r] order.');
    positive = ["decayRate", "strictnessEpsilon", "dilationTimeScale"];
    for name = positive
        scalar = double(cfg.synthesis.(name));
        assert(isscalar(scalar) && isfinite(scalar) && scalar > 0, ...
            "cfg.synthesis.%s must be positive and finite.", name);
    end
    ceiling = double(cfg.synthesis.pCeiling);
    assert(isscalar(ceiling) && ceiling >= 1 + cfg.synthesis.strictnessEpsilon, ...
        "cfg.synthesis.pCeiling must allow the normalized Lyapunov matrices.");
end

function variables = synthesisVariables()
% synthesisVariables Metric vertices, common X and affine yaw column.
    variables = struct();
    variables.P = {sdpvar(2, 2, 'symmetric'), sdpvar(2, 2, 'symmetric'), sdpvar(2, 2, 'symmetric')};
    variables.X = sdpvar(2, 2, 'full');
    % Both innovation columns are synthesized; no exact disturbance cancellation is imposed.
    variables.basis = struct('accelerationReciprocal', sdpvar(2, 1, 'full'), ...
        'yawConstant', sdpvar(2, 1, 'full'), 'yawSpeed', sdpvar(2, 1, 'full'));
end

function [constraints, blocks] = certificateConstraints( ...
        variables, gainSquared, domain, model, sigma, cfg)
% certificateConstraints Jointly affine expanded LMIs, four speed controls with two rates at each.
% On the physical curve, R=X*(A-L*C) and S=X*Bd.
% A null-space congruence recovers the original P-metric inequality. The
% off-curve noise extension must use Gq, not v*q*Gq.
    margin = double(cfg.strictnessEpsilon);
    epsilon = double(cfg.dilationTimeScale);
    processScale = diag(double(cfg.processErrorScale(:)));
    X = variables.X;
    constraints = [];
    blocks = cell(domain.numLmis, 1);
    for idx = 1:3
        P = variables.P{idx};
        constraints = [constraints, P >= (1 + margin)*eye(2)]; %#ok<AGROW>
        if isfinite(cfg.pCeiling)
            constraints = [constraints, P <= cfg.pCeiling*eye(2)]; %#ok<AGROW>
        end
    end
    processInjection = X*double(cfg.processDistribution)*processScale;
    for idx = 1:domain.numVertices
        weights = domain.metricCoordinates(:,idx);
        P = weights(1)*variables.P{1} + weights(2)*variables.P{2} + weights(3)*variables.P{3};
        rho = domain.rho(:, idx);
        Y = lateralObserverSupport.evaluateLateralGainBasis(variables.basis, rho);
        R = X*domain.vertexA(:, :, idx) - Y*model.C;
        speedColumn = variables.basis.accelerationReciprocal;
        S = [-sigma(1)*speedColumn, -sigma(2)*Y(:, 2)];
        % Process disturbance enters only the state dynamics without output feedthrough.
        inputBlock = [processInjection, S];
        for rateIdx = 1:domain.numRateVertices
            rate = domain.coordinateRateVertices(:, rateIdx, idx);
            Pdot = rate(1)*variables.P{1} + rate(2)*variables.P{2} + rate(3)*variables.P{3};
            Phi = Pdot + R + R.' + 2*cfg.decayRate*P;
            block = [Phi, P - X + epsilon*R.', inputBlock; ...
                P - X.' + epsilon*R, -epsilon*(X + X.'), epsilon*inputBlock; ...
                inputBlock.', epsilon*inputBlock.', -gainSquared*eye(4)];
            constraints = [constraints, block <= -margin*eye(size(block, 1))]; %#ok<AGROW>
            blocks{domain.numRateVertices*(idx - 1) + rateIdx} = block;
        end
    end
end
