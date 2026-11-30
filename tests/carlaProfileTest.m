classdef carlaProfileTest < matlab.unittest.TestCase
% carlaProfileTest: The CARLA perception profile and its support changes.
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            setupVehicleLocalization;
        end
    end
    methods (Test)
        function sensorValuesApplyToBothProducts(testCase)
            for mode=["coarseProbabilityCloud","offline"]
                cfg=perceptionConfig("Carla",mode);
                testCase.verifyEqual(cfg.featureNames,["curb","pole","facade"]);
                testCase.verifyEqual(cfg.frameCalibration,lidarFrameCalibrationConfig("carla"));
                testCase.verifyEqual(cfg.downtownCurb.surfaceCheck.minStep,0.040);
                testCase.verifyEqual(cfg.facadeSurface.seed.minimumPatchHeight,2.48);
                testCase.verifyEqual(cfg.groundSegmentation.slopeGridPriorHeight,-2);
            end
        end
        function carlaCalibrationIsTheRoofLidarAtTheReferencePoint(testCase)
            c=lidarFrameCalibrationConfig("carla");
            testCase.verifyEqual(c.rotation,eye(3));
            testCase.verifyEqual(c.translation,[1.38776 0 2],'AbsTol',1e-12);
            testCase.verifyEqual(c.identifier,"carla-town10hd-lincoln-mkz-roof-20261001-v1");
        end
        function continuousSupportSpanDefaultsToOneMetre(testCase)
            % Two pillars: a 1.4 m and a 2.4 m dense vertical run.
            z=[(0:0.1:1.4).';(0:0.1:2.4).'];
            ids=[ones(15,1);2*ones(25,1)];
            pillars=struct('pointPillarLinIdx',int32(ids),'points',[zeros(numel(z),2),z], ...
                'pointAttributes',struct());
            three=continuousPillarHeightSupport(pillars,[2 1],4);
            four=continuousPillarHeightSupport(pillars,[2 1],4,1);
            tall=continuousPillarHeightSupport(pillars,[2 1],4,2);
            testCase.verifyEqual(three,four);
            testCase.verifyEqual(double(three(:).'),[1.4 2.4]/0.5,'AbsTol',1e-6);
            testCase.verifyEqual(double(tall(:).'),[0 2.4/0.5],'AbsTol',1e-6);
        end
    end
end
