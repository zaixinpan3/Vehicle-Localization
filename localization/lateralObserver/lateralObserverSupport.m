classdef lateralObserverSupport
% lateralObserverSupport Bicycle model and gain scheduling of the lateral observer.
% Static methods build the LPV bicycle matrices, evaluate the model, map speed
% to scheduling coordinates and triangle vertices, schedule the metric and transformed gain, and
% verify the vehicle parameters of a stored design.
% Example: K = lateralObserverSupport.scheduleLateralObserverGain(design,speed).

    properties (Constant)
        certificateMethod = "column-affine-coupled-iss-v14"
    end

    methods (Static)
        function model = lateralBicycleModel(vehicle)
        % lateralBicycleModel Build the nominal bicycle model with outputs [Vx*ay; r].
        % State x = [vy; r], steering delta, and y = [Vx*ay; r] = C*x + D*delta.
        % A(rho) = A0 + Vx*A1 + (1/Vx)*A2; C is constant, D = Vx*D1.
            requiredFields = ["mass", "yawInertia", "lf", "lr", "frontCorneringStiffness", "rearCorneringStiffness"];
            for fieldName = requiredFields
                assert(isfield(vehicle, fieldName) && isscalar(vehicle.(fieldName)) && ...
                    isfinite(vehicle.(fieldName)) && vehicle.(fieldName) > 0, ...
                    "vehicle.%s must be a positive finite scalar.", fieldName);
            end

            mass = double(vehicle.mass);
            yawInertia = double(vehicle.yawInertia);
            lf = double(vehicle.lf);
            lr = double(vehicle.lr);
            frontStiffness = double(vehicle.frontCorneringStiffness);
            rearStiffness = double(vehicle.rearCorneringStiffness);

            stiffnessSum = frontStiffness + rearStiffness;
            stiffnessMoment = (lr .* rearStiffness) - (lf .* frontStiffness);
            stiffnessSecondMoment = (lf.^2 .* frontStiffness) + (lr.^2 .* rearStiffness);

            model = struct();
            model.vehicle = vehicle;
            model.stateNames = ["lateralVelocity", "yawRate"];
            model.outputNames = ["speedTimesLateralAcceleration", "yawRate"];

            % A(rho) = A0 + Vx A1 + (1/Vx) A2
            model.A0 = zeros(2, 2);
            model.A1 = [0.0, -1.0; 0.0, 0.0];
            model.A2 = [-stiffnessSum ./ mass, stiffnessMoment ./ mass; ...
                stiffnessMoment ./ yawInertia, -stiffnessSecondMoment ./ yawInertia];

            model.C = [model.A2(1, :); 0, 1];
            model.B = [frontStiffness ./ mass; (lf .* frontStiffness) ./ yawInertia];
            model.D1 = [frontStiffness/mass; 0];
        end

        function [A, C, D] = evaluateLateralModel(model, rho)
        % evaluateLateralModel: Evaluate the LPV lateral model at one scheduling
        % point. The two components of rho are treated as independent coordinates,
        % because the polytope vertices used by the synthesis do not all lie on the
        % physical curve rho = [Vx; 1/Vx].
        %
        % Input:
        %   model: struct from lateralObserverSupport.lateralBicycleModel
        %   rho: [2 x 1] scheduling point [rho1; rho2]
        %
        % Output:
        %   A: [2 x 2] state matrix at rho
        %   C: [2 x 2] constant virtual-acceleration and yaw-rate output matrix
        %   D: [2 x 1] known steering feedthrough coefficient
            rho = double(rho(:));
            assert(numel(rho) == 2 && all(isfinite(rho)), "rho must be a finite [2 x 1] scheduling point.");
            A = model.A0 + (rho(1) .* model.A1) + (rho(2) .* model.A2);
            C = model.C;
            D = rho(1)*model.D1;
        end

        function alpha = schedulingCoordinates(polytope, longitudinalSpeed)
        % schedulingCoordinates Barycentric coordinates of [Vx;1/Vx].
        % The certificate also covers the derivative of these coordinates.
            longitudinalSpeed = double(longitudinalSpeed);
            assert(isscalar(longitudinalSpeed) && isfinite(longitudinalSpeed) && longitudinalSpeed > 0, ...
                "longitudinalSpeed must be a positive finite scalar.");
            alpha = polytope.S \ [longitudinalSpeed; 1.0 ./ longitudinalSpeed; 1.0];
        end

        function polytope = buildSchedulingPolytope(speedRange)
        % buildSchedulingPolytope Define the three reference points of the affine metric.
        % The endpoints and the intersection of their tangents give nonnegative
        % barycentric coordinates for every physical scheduling point.
        %
        % Input:
        %   speedRange: [1 x 2] positive longitudinal speed bounds [Vmin, Vmax]
        %
        % Output:
        %   polytope: struct with vertices [2 x 3], S [3 x 3], speedRange, and the
        %       vertex speeds used for reporting
            speedRange = double(speedRange(:).');
            assert(numel(speedRange) == 2 && all(isfinite(speedRange)) && all(speedRange > 0) && ...
                speedRange(1) < speedRange(2), ...
                "speedRange must be [Vmin, Vmax] with 0 < Vmin < Vmax.");

            minimumSpeed = speedRange(1);
            maximumSpeed = speedRange(2);
            harmonicMeanSpeed = (2.0 .* minimumSpeed .* maximumSpeed) ./ (minimumSpeed + maximumSpeed);

            vertices = [minimumSpeed, maximumSpeed, harmonicMeanSpeed; ...
                1.0 ./ minimumSpeed, 1.0 ./ maximumSpeed, 2.0 ./ (minimumSpeed + maximumSpeed)];
            S = [vertices; ones(1, 3)];
            assert(abs(det(S)) > eps(max(abs(S(:)))), "The scheduling polytope is degenerate for the requested speed range.");

            polytope = struct();
            polytope.vertices = vertices;
            polytope.S = S;
            polytope.speedRange = speedRange;
            polytope.vertexSpeeds = vertices(1, :);
        end

        function rate = schedulingCoordinateRates(polytope, longitudinalSpeed, speedRate)
        % schedulingCoordinateRates Differentiate [Vx; 1/Vx; 1] exactly.
            assert(isscalar(longitudinalSpeed) && isfinite(longitudinalSpeed) && longitudinalSpeed > 0, ...
                "longitudinalSpeed must be positive and finite.");
            assert(isscalar(speedRate) && isfinite(speedRate), "speedRate must be finite.");
            rate = polytope.S\[speedRate; -speedRate/longitudinalSpeed^2; 0];
        end

        function domain = buildCertificateDomain(model, polytope, speedRateRange)
        % Four cubic control points couple speed to its two acceleration endpoints.
            speedRateRange = double(speedRateRange(:).');
            assert(numel(speedRateRange) == 2 && all(isfinite(speedRateRange)) && ...
                speedRateRange(1) <= 0 && speedRateRange(2) >= 0 && ...
                speedRateRange(1) < speedRateRange(2), ...
                "speedRateRange must be finite [amin,amax] with amin <= 0 <= amax and amin < amax.");
            a = polytope.speedRange(1);
            b = polytope.speedRange(2);
            % Columns are triangle coordinates of the four joint speed controls.
            alpha = [1, b/(a+2*b), 0, 0; ...
                     0, 0, a/(2*a+b), 1; ...
                     0, (a+b)/(a+2*b), (a+b)/(2*a+b), 0];
            d = [a^2, a*(a+2*b)/3, b*(2*a+b)/3, b^2];
            rho = polytope.vertices*alpha;
            domain = struct('numVertices',4,'numRateVertices',2,'numLmis',8, ...
                'speedRateRange',speedRateRange,'metricCoordinates',alpha,'rho',rho, ...
                'vertexA',zeros(2,2,4),'coordinateRateVertices',zeros(3,2,4));
            for k = 1:4
                domain.vertexA(:,:,k) = lateralObserverSupport.evaluateLateralModel(model,rho(:,k));
                domain.coordinateRateVertices(:,:,k) = polytope.S\ ...
                    [speedRateRange; -speedRateRange/d(k); zeros(1,2)];
            end
        end

        function [Y, noise] = evaluateLateralGainBasis(basis, rho)
        % evaluateLateralGainBasis Transformed virtual-output and physical-noise gains.
        % The lifted coordinates rho=[v;q] need not satisfy v*q=1 here.
            rho = double(rho(:));
            assert(numel(rho) == 2 && all(isfinite(rho)), "rho must contain two finite coordinates.");
            yaw = basis.yawConstant + rho(1)*basis.yawSpeed + rho(2)*basis.yawReciprocal;
            Y = [basis.accelerationConstant + rho(2)*basis.accelerationReciprocal, yaw];
            if nargout > 1
                noise = [rho(1)*basis.accelerationConstant + basis.accelerationReciprocal, yaw];
            end
        end

        function [L, P, Pdot] = scheduleLateralObserverGain(design, longitudinalSpeed, speedRate)
        % scheduleLateralObserverGain Recover affine L=X\Y and independently schedule P.
        % X is common; P(v) is the Lyapunov metric certified by expanded LMIs.
        % Endpoint clamping is for evaluation only; runtime withdraws aiding
        % outside the positive-speed interval. Pdot needs d(Vx)/dt, not ax.
            longitudinalSpeed = double(longitudinalSpeed);
            assert(isscalar(longitudinalSpeed) && isfinite(longitudinalSpeed), ...
                "The scheduling speed must be a finite scalar.");
            speedRange = design.polytope.speedRange;
            clampedSpeed = min(max(longitudinalSpeed, speedRange(1)), speedRange(2));
            Y = lateralObserverSupport.evaluateLateralGainBasis( ...
                design.gainBasis, [clampedSpeed; 1/clampedSpeed]);
            L = design.gainRecoveryMatrix\Y;
            if nargout > 1
                alpha = lateralObserverSupport.schedulingCoordinates(design.polytope, clampedSpeed);
                P = sum(design.vertexLyapunovMatrices.*reshape(alpha, 1, 1, 3), 3);
            end
            if nargout > 2
                assert(nargin >= 3, "Supply the scheduling speed derivative to evaluate Pdot.");
                rates = lateralObserverSupport.schedulingCoordinateRates(design.polytope, clampedSpeed, speedRate);
                Pdot = sum(design.vertexLyapunovMatrices.*reshape(rates, 1, 1, 3), 3);
                if longitudinalSpeed < speedRange(1) || longitudinalSpeed > speedRange(2)
                    Pdot(:) = 0;
                end
            end
        end

        function assertLateralVehicleMatches(design,cfg)
        % assertLateralVehicleMatches Reject gains synthesized for another vehicle.
        % Passing an explicit sensitivity configuration is supported, but
        % a saved certificate cannot silently be relabeled with a different model.
            assert(isfield(design,'model') && isfield(design.model,'vehicle') && ...
                isfield(cfg,'vehicle') && isequaln(design.model.vehicle,cfg.vehicle), ...
                'VehicleLocalization:VehicleParameterMismatch', ...
                'Saved lateral gains do not match the requested vehicle. Re-synthesize using lateralObserverConfig, or pass an explicit sensitivity configuration with matching gains.');
        end
    end
end
