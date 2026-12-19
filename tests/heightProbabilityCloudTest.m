classdef heightProbabilityCloudTest < matlab.unittest.TestCase
% Retained height, map lifting and the planar localization marginal.
    methods (TestClassSetup)
        function paths(~)
            setupVehicleLocalization();
        end
    end
    methods (Test)
        function retainsFullEmpiricalCovarianceAfterTilt(testCase)
            points=[1 2 3;2 1 5;3 4 4;5 3 8];
            angle=0.2;
            tilt=[cos(angle) 0 sin(angle);0 1 0;-sin(angle) 0 cos(angle)];
            expected=points*tilt.';
            moments=aggregatePlanarCellMoments(points,ones(4,1),1,tilt);
            actual=heightProbabilityCloudTest.unpack(moments);
            testCase.verifyEqual([moments.mean,moments.meanZ],mean(expected,1),'AbsTol',1e-12);
            testCase.verifyEqual(actual,cov(expected,1),'AbsTol',1e-12);
        end
        function emptyAndSingletonHaveDefinedHeightMoments(testCase)
            empty=aggregatePlanarCellMoments(zeros(0,3),zeros(0,1),2);
            one=aggregatePlanarCellMoments([1 2 3],1,2);
            testCase.verifyEqual(empty.meanZ,zeros(2,1),'AbsTol',0);
            testCase.verifyEqual(one.meanZ,[3;0],'AbsTol',0);
            testCase.verifyEqual(one.heightCovariance,zeros(2,3),'AbsTol',0);
        end
        function heightReferenceMatchesOfflineCoordinateTransform(testCase)
            row=array2table([10 -20 123 cos(0.1) 0 sin(0.1) 0], ...
                'VariableNames',{'pose_x_m','pose_y_m','pose_z_m','pose_qw','pose_qx','pose_qy','pose_qz'});
            [pose,tilt,height]=localizationSupport.poseRowToPlanarPose(row);
            points=[1 2 3;4 -1 2];
            yaw=[cos(pose(3)) -sin(pose(3)) 0;sin(pose(3)) cos(pose(3)) 0;0 0 1];
            actual=points*tilt.'*yaw.'+[pose(1:2),height];
            testCase.verifyEqual(actual,registerPointsToGlobalFrame(points,row),'AbsTol',1e-12);
            testCase.verifyEqual(height,123,'AbsTol',0);
        end
        function planarMapDoesNotInventHeight(testCase)
            [cfg,points,labels,frames]=heightProbabilityCloudTest.mapFixture();
            map=buildTemporalStabilityGmmMap(points(:,1:2),labels,frames,cfg);
            cloud=temporalMapToProbabilityCloud(map);
            testCase.verifyFalse(any(cloud.components.heightAvailable));
            testCase.verifyTrue(all(isnan(cloud.components.meanXYZ(:,3))));
            testCase.verifyError(@() localizationSupport.projectSemanticProbabilityCloud(cloud,3), ...
                'VehicleLocalization:HeightUnavailable');
        end
        function aggregatesWithinAndBetweenPillarHeight(testCase)
            [ground,offGround,cfg,points]=heightProbabilityCloudTest.groundFixture();
            cloud=buildCoarseSemanticProbabilityCloud(ground,offGround,cfg);
            spatial=localizationSupport.projectSemanticProbabilityCloud(cloud,3);
            testCase.verifyEqual(spatial.components.mean,mean(points,1),'AbsTol',1e-12);
            testCase.verifyEqual(spatial.components.covariance,cov(points,1),'AbsTol',1e-10);
            testCase.verifyEqual(spatial.components.covariance(1:2,1:2),cloud.components.covariance,'AbsTol',0);
            testCase.verifyEqual(spatial.components.mixtureWeight,cloud.components.mixtureWeight,'AbsTol',0);
        end
        function heightLiftPreservesTemporalMapXYAndMass(testCase)
            [cfg,points,labels,frames]=heightProbabilityCloudTest.mapFixture();
            planar=buildTemporalStabilityGmmMap(points(:,1:2),labels,frames,cfg);
            spatial=buildTemporalStabilityGmmMap(points,labels,frames,cfg);
            xyCloud=temporalMapToProbabilityCloud(planar);
            jointCloud=temporalMapToProbabilityCloud(spatial);
            full=localizationSupport.projectSemanticProbabilityCloud(jointCloud,3);
            expectedZ=30+0.2*full.components.mean(:,1)-0.1*full.components.mean(:,2);
            testCase.verifyEqual(jointCloud.components.mean,xyCloud.components.mean,'AbsTol',0);
            testCase.verifyEqual(jointCloud.components.covariance,xyCloud.components.covariance,'AbsTol',0);
            testCase.verifyEqual(jointCloud.components.mixtureWeight,xyCloud.components.mixtureWeight,'AbsTol',0);
            testCase.verifyEqual(full.components.mean(:,3),expectedZ,'AbsTol',1e-10);
            testCase.verifyEqual(queryTemporalStabilityGmmMap(spatial,[1 0],"curb"), ...
                queryTemporalStabilityGmmMap(planar,[1 0],"curb"),'AbsTol',0);
        end
        function spatialCloudUsesExactXYMarginal(testCase)
            scan=heightProbabilityCloudTest.spatialCloud();
            map=heightProbabilityCloudTest.transform(scan,[1.2,-.7,.16],5);
            query=[1.1;-.6;.12];
            actual=localizationSupport.evaluateOverlapGradient(map,scan,query);
            expected=localizationSupport.evaluateOverlapGradient( ...
                localizationSupport.projectSemanticProbabilityCloud(map,2), ...
                localizationSupport.projectSemanticProbabilityCloud(scan,2),query);
            testCase.verifyEqual(actual.score,expected.score);
            testCase.verifyEqual(actual.gradient,expected.gradient);
            testCase.verifyEqual(actual.gram,expected.gram);
        end
        function verticalMismatchPreservesPlanarAlignment(testCase)
            scan=heightProbabilityCloudTest.spatialCloud();
            map=scan;map.components.mean(:,3)=map.components.mean(:,3)+2;
            actual=localizationSupport.evaluateOverlapGradient(map,scan,zeros(3,1));
            aligned=localizationSupport.evaluateOverlapGradient(scan,scan,zeros(3,1));
            testCase.verifyEqual(actual.score,aligned.score);
            testCase.verifyEqual(actual.gradient,zeros(3,1),AbsTol=1e-12);
            testCase.verifyEqual(map.components.mean(:,3)-scan.components.mean(:,3),2*ones(6,1),AbsTol=1e-12);
        end
        function invalidRetainedCovarianceIsRejected(testCase)
            cloud=distributionRegistrationTest.exampleCloud();
            cloud.components.meanXYZ=[cloud.components.mean,zeros(6,1)];
            cloud.components.covarianceXYZ=repmat(diag([1 1 -1]),1,1,6);
            cloud.components.heightAvailable=true(6,1);
            testCase.verifyError(@() mappingSupport.validateSemanticProbabilityCloud(cloud),'VehicleLocalization:InvalidCovariance');
        end
    end
    methods (Static)
        function covariance=unpack(m)
            a=m.covariance; h=m.heightCovariance;
            covariance=[a(1) a(2) h(1);a(2) a(3) h(2);h(1) h(2) h(3)];
        end
        function cloud=spatialCloud()
            cloud=distributionRegistrationTest.exampleCloud();
            c=cloud.components.covariance(:,:,1); b=c*[0.4;-0.25];
            covariance=[c b;b.' 0.12^2+[0.4 -0.25]*b];
            cloud.components.mean=[cloud.components.mean,[0;0.8;-0.1;0.2;2;0.1]];
            cloud.components.covariance=repmat(covariance,1,1,6);
        end
        function cloud=transform(cloud,pose,height)
            r=[cos(pose(3)) -sin(pose(3)) 0;sin(pose(3)) cos(pose(3)) 0;0 0 1];
            cloud.components.mean=cloud.components.mean*r.'+[pose(1:2),height];
            for k=1:cloud.components.numComponents
                cloud.components.covariance(:,:,k)=r*cloud.components.covariance(:,:,k)*r.';
            end
        end
        function [ground,offGround,cfg,points]=groundFixture()
            points=[0.1 0.1 1;0.2 0.2 1.1;0.4 0.1 1.3;0.5 0.2 1.7;0.2 0.15 1.2;0.5 0.16 1.4];
            moments=aggregatePlanarCellMoments(points,[1;1;2;2;1;2],2);
            ground=struct('curbCellMask',[true true],'curbProbability',[0.8 0.8], ...
                'cellOrigin',[0 0],'cellSize',[0.3 0.3],'stats',struct('countMap',[3 3]),'moments',moments);
            offGround=struct(); cfg=coarseSemanticProbabilityCloudConfig();
            cfg.semanticNames="curb"; cfg.xMin=0; cfg.yMin=0; cfg.xMax=1; cfg.yMax=1;
            cfg.minCovarianceEigenvalue=1e-10; cfg.regularizationVariance=0;
            cfg.minimumConditionalHeightVariance=1e-10;
        end
        function [cfg,points,labels,frames]=mapFixture()
            cfg=temporalStabilityMapConfig(); cfg.classes="curb"; cfg.classParams=cfg.classParams([]);
            cfg.defaultParams.maxComponentsPerTile=1;
            cfg.defaultParams.minComponentPoints=2;
            x=repmat((0:0.75:3).',3,1); y=[zeros(5,1);0.05*ones(5,1);-0.04*ones(5,1)];
            points=[x,y,30+0.2*x-0.1*y]; labels=repmat("curb",15,1); frames=repelem((1:3).',5);
        end
    end
end
