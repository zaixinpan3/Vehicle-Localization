function design = designLateralObserverGains(cfg)
% designLateralObserverGains Synthesize column-separated affine lateral gains.
% Measurements are [Vx*ay; r], with known steering feedthrough subtracted.
% Schedule P(v) independently of Y(v) = X*L(v), with a common invertible X.
% The virtual acceleration column is affine in 1/v and the yaw column in (v,1/v).
% The SDP determines all five column coefficients jointly with the metric.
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
    design.certificateMethod = lateralObserverSupport.certificateMethod;
    design.gainRecoveryMatrix = value(variables.X);
    design.gainBasis = structfun(@value, variables.basis, 'UniformOutput', false);
    % After factoring out (vx-vs), the mismatch matrix is separately affine
    % in 1/vx and 1/vs. Its norm is bounded by the four corner values.
    design.schedulingMismatchGain = 0;
    for scheduledSpeed = polytope.speedRange
        [~, noise] = lateralObserverSupport.evaluateLateralGainBasis( ...
            design.gainBasis, [scheduledSpeed; 1/scheduledSpeed]);
        reciprocal = model.A2 - (design.gainRecoveryMatrix\noise(:,1))*model.C(1,:);
        for trueSpeed = polytope.speedRange
            mismatch = model.A1 - reciprocal/(trueSpeed*scheduledSpeed);
            design.schedulingMismatchGain = max(design.schedulingMismatchGain, norm(mismatch,2));
        end
    end
    design.vertexLyapunovMatrices = zeros(2, 2, 3);
    design.vertexY = zeros(2, 2, 3);
    design.vertexGains = zeros(2, 2, 3);
    design.vertexNoiseBounds = zeros(3,1);
    for idx = 1:3
        design.vertexLyapunovMatrices(:, :, idx) = value(variables.P{idx});
        [Y, noise] = lateralObserverSupport.evaluateLateralGainBasis( ...
            design.gainBasis, polytope.vertices(:, idx));
        design.vertexY(:, :, idx) = Y;
        design.vertexGains(:, :, idx) = design.gainRecoveryMatrix\Y;
        design.vertexNoiseBounds(idx) = norm(design.gainRecoveryMatrix\(noise*diag(sigma)),2);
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
% synthesisVariables Metric vertices, common recovery matrix and five gain vectors.
    variables = struct();
    variables.P = {sdpvar(2, 2, 'symmetric'), sdpvar(2, 2, 'symmetric'), sdpvar(2, 2, 'symmetric')};
    variables.X = sdpvar(2, 2, 'full');
    % Both innovation columns are synthesized; no exact disturbance cancellation is imposed.
    variables.basis = struct('accelerationConstant', sdpvar(2, 1, 'full'), ...
        'accelerationReciprocal', sdpvar(2, 1, 'full'), 'yawConstant', sdpvar(2, 1, 'full'), ...
        'yawSpeed', sdpvar(2, 1, 'full'), 'yawReciprocal', sdpvar(2, 1, 'full'));
end

function [constraints, blocks] = certificateConstraints( ...
        variables, gainSquared, domain, model, sigma, cfg)
% certificateConstraints Jointly affine expanded LMIs, four speed controls with two rates at each.
% On the physical curve, R=X*(A-L*C) and S=X*Bd.
% The physical acceleration-noise coefficient extends affinely to each joint vertex.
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
        [Y, noise] = lateralObserverSupport.evaluateLateralGainBasis(variables.basis, rho);
        R = X*domain.vertexA(:, :, idx) - Y*model.C;
        S = -noise*diag(sigma);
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
