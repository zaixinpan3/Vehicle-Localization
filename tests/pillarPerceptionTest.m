classdef pillarPerceptionTest < matlab.unittest.TestCase
% pillarPerceptionTest: Execution boundary, sparse storage and refinement contract.
    methods (TestClassSetup)
        function paths(~)
            run(fullfile(fileparts(fileparts(mfilename('fullpath'))),'setupVehicleLocalization.m'));
        end
    end
    methods (Test)
        function sparsePillarsNeverAllocateHeightVolume(testCase)
            cfg=pillarGridConfig();
            points=[10 2 0;10.01 2.01 50;11 3 5];
            pillars=pillarizePointCloud(points,cfg);
            testCase.verifyFalse(isfield(pillars,'pointVoxelSub'));
            testCase.verifySize(pillars.statistics.covarianceXYZ,[2 6]);
            testCase.verifyEqual(pillars.pointPillarLinIdx(1),pillars.pointPillarLinIdx(2));
            testCase.verifyEqual(pillars.statistics.count,[2;1]);
        end
        function fineLayersFollowTheSuppliedHeightReference(testCase)
            cfg=pillarGridConfig("offline");
            points=[10 2 -0.8;10.1 2.1 4;10.1 2.1 -0.3;11 3 0.5;NaN 0 0];
            pillars=pillarizePointCloud(points,cfg);
            grid=voxelizePillars(pillars,0.5,-1);
            % Layer edges sit on multiples of 0.5 m, not on the lowest return,
            % and a return exactly on the top edge keeps its own layer.
            testCase.verifyEqual(grid.gridConfig.minCorner,[pillars.gridConfig.minCorner,-1],'AbsTol',1e-12);
            testCase.verifyEqual(grid.gridConfig.dims,[pillars.gridConfig.dims,11]);
            testCase.verifyEqual(grid.gridConfig.voxelSize,[0.3 0.3 0.5]);
            testCase.verifyEqual(grid.points,points(1:4,:));
            testCase.verifyEqual(grid.pointIndices,int32((1:4).'));
            testCase.verifyEqual(grid.pointVoxelSub,int32([pillars.pointPillarSub,[1;11;2;4]]));
            testCase.verifyEqual(grid.pointVoxelLinIdx,int32(sub2ind(grid.gridConfig.dims, ...
                double(grid.pointVoxelSub(:,1)),double(grid.pointVoxelSub(:,2)),double(grid.pointVoxelSub(:,3)))));
            testCase.verifyFalse(any(isfield(grid,{'count','sumX','voxelPointLocalIdx'})));
            empty=voxelizePillars(pillarizePointCloud(zeros(0,3),cfg),0.5,0);
            testCase.verifyEqual(empty.gridConfig.dims,[pillars.gridConfig.dims,1]);
            testCase.verifySize(empty.pointVoxelSub,[0 3]);
        end
        function momentAggregationUsesActualReturnLocations(testCase)
            moments=aggregatePlanarCellMoments([0 0;0.2 0.4;2 3],[1;1;2],3);
            testCase.verifyEqual(moments.mean(1,:),[0.1 0.2],'AbsTol',1e-12);
            testCase.verifyEqual(moments.covariance(1,:),[0.01 0.02 0.04],'AbsTol',1e-12);
            testCase.verifyEqual(moments.count,[2;1;0]);
        end
        function tiltProjectionMatchesFullOfflineTransform(testCase)
            angle=0.12; yaw=-0.4;
            tilt=[cos(angle) 0 sin(angle);0 1 0;-sin(angle) 0 cos(angle)];
            rotation=[cos(yaw) -sin(yaw) 0;sin(yaw) cos(yaw) 0;0 0 1];
            points=[10 2 -1;10.2 2.1 3;10.1 2.2 5];
            moments=aggregatePlanarCellMoments(points,ones(3,1),1,tilt);
            actualMean=moments.mean*rotation(1:2,1:2).';
            expected=points*(rotation*tilt).';
            testCase.verifyEqual(actualMean,mean(expected(:,1:2),1),'AbsTol',1e-12);
            covariance=[moments.covariance(1) moments.covariance(2);moments.covariance(2) moments.covariance(3)];
            testCase.verifyEqual(rotation(1:2,1:2)*covariance*rotation(1:2,1:2).', ...
                cov(expected(:,1:2),1),'AbsTol',1e-12);
        end
        function allRejectedCandidatesStayEmpty(testCase)
            frame=struct('x',[10;10.1;12],'y',[2;2.1;3],'z',[1;1;1],'intensity',[4;5;100]);
            gc=struct('groundOriginalPointIdx',zeros(0,1));
            grid=struct('pointPillarLinIdx',[1;1;2],'pointIndices',[1;2;3]);
            context=struct('voxelGrid',grid,'ground',struct(),'groundContext',gc);
            candidates=struct('semanticNames',"trafficSign",'pillarIndices',{{1}});
            cfg=perceptionConfig();cfg.offGroundFeatures.trafficSignIntensityThreshold=10;
            fine=refinePerceptionCandidates(frame,candidates,context,cfg);
            testCase.verifyFalse(any(fine.featureMasks.trafficSign));
            testCase.verifyEqual(fine.refinement.trafficSign.evaluatedPointIndices,[1;2]);
            testCase.verifyEqual(fine.refinement.trafficSign.accepted,false(2,1));
        end
        function onlineAndOfflineUseTheirOwnLattices(testCase)
            dataRoot=string(getenv('VEHICLE_LOCALIZATION_DATA_ROOT'));
            testCase.assumeTrue(isfile(fullfile(dataRoot,'processed','MissisipiPointClouds.mat')));
            frame=loadPointCloudFrame(fullfile(dataRoot,'processed','MissisipiPointClouds.mat'),260);
            cfg=perceptionConfig();
            online=perceiveFrame(frame,cfg);
            testCase.verifyEqual(online.executionMode,"coarseProbabilityCloud");
            testCase.verifyFalse(isfield(online,'featureMasks'));
            testCase.verifyFalse(isfield(online,'voxelGrid'));
            testCase.verifyEqual(online.candidates.productType,"sparseSemanticPillarCandidates");
            testCase.verifyEqual(online.candidates.geometry.cellSize,[0.6 0.6]);
            testCase.verifyEqual(online.candidates.geometry.mapSize,[100 100]);
            testCase.verifyEqual(online.probabilityCloud.geometry.resolution,1.2);
            % Switching the mode after construction leaves the lattice behind.
            cfg.executionMode="offline";
            testCase.verifyError(@() perceiveFrame(frame,cfg),'perception:LatticeModeMismatch');
            offline=perceiveFrame(frame,perceptionConfig("Mississippi","offline"));
            testCase.verifyEqual(offline.candidates.geometry.cellSize,[0.3 0.3]);
            testCase.verifyEqual(offline.candidates.geometry.mapSize,[334 334]);
            testCase.verifyEqual(offline.probabilityCloud.geometry.resolution,0.9);
            for name=["curb","pole"]
                audit=offline.refinement.(name);
                testCase.verifyEqual(audit.evaluatedPointIndices,audit.candidatePointIndices);
                testCase.verifyEqual(find(offline.featureMasks.(name)), ...
                    sort(audit.candidatePointIndices(audit.accepted)));
                testCase.verifyGreaterThan(audit.numEvaluated,0);
            end
        end
        function recordedFineDecisionsMatchReviewedExpectations(testCase)
            dataRoot=string(getenv('VEHICLE_LOCALIZATION_DATA_ROOT'));
            matPath=fullfile(dataRoot,'processed','MissisipiPointClouds.mat');
            testCase.assumeTrue(isfile(matPath));
            cfg=perceptionConfig("Mississippi","offline");
            for frameIndex=[260 300 326 370 450 550 700 850 1000 1150 150 600 900 1100 200 500 800 1050]
                frame=loadPointCloudFrame(matPath,frameIndex);
                actual=perceiveFrame(frame,cfg);
                expected=expectedFinePerception("Missisipi",frameIndex);
                testCase.verifyEqual(actual.featureMasks.pole,expected.featureMasks.pole);
                testCase.verifyEqual(actual.featureMasks.curb,expected.featureMasks.curb);
            end
        end
    end
end
