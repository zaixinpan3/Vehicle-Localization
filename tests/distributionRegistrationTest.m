classdef distributionRegistrationTest < matlab.unittest.TestCase
% distributionRegistrationTest: Directional score geometry, map units and failure gates.
    properties (TestParameter)
        dimension = struct('xy',2,'xyz',3)
    end
    methods (TestClassSetup)
        function paths(~)
            run(fullfile(fileparts(fileparts(mfilename('fullpath'))),'setupVehicleLocalization.m'));
        end
    end
    methods (Test)
        function zeroMassComponentsPreserveScoreAndGradient(testCase,dimension)
            source=heightProbabilityCloudTest.spatialCloud();
            target=heightProbabilityCloudTest.transform(source,[1.2 -0.7 0.16],0);
            moving=localizationSupport.projectSemanticProbabilityCloud(source,dimension);
            fixed=localizationSupport.projectSemanticProbabilityCloud(target,dimension);
            pose=[1.1;-.6;.12];
            reference=localizationSupport.evaluateOverlapGradient(fixed,moving,pose);
            actual=localizationSupport.evaluateOverlapGradient( ...
                testCase.withZeroMassComponents(fixed),testCase.withZeroMassComponents(moving),pose);
            testCase.verifyEqual(actual.score,reference.score,AbsTol=1e-12);
            testCase.verifyEqual(actual.gradient,reference.gradient,AbsTol=1e-12);
            testCase.verifyEqual(actual.gram,reference.gram,AbsTol=1e-12);
        end
        function analyticGradientIncludesCovarianceRotation(testCase)
            moving=distributionRegistrationTest.exampleCloud();
            fixed=distributionRegistrationTest.transform(moving,[1.2,-.7,.16]);
            pose=[1.1;-.6;.12];
            [m,native]=localizationSupport.evaluateOverlapGradient(fixed,moving,pose);
            numerical=zeros(3,1);
            for k=1:3
                step=zeros(3,1);step(k)=1e-6;
                numerical(k)=(native(pose+step).score-native(pose-step).score)/(2e-6);
            end
            testCase.verifyEqual(m.gradient,-numerical,AbsTol=1e-7);
        end
        function classMassDeterminesRelativeInfluence(testCase)
            scan=distributionRegistrationTest.exampleCloud();
            m=localizationSupport.evaluateOverlapGradient(scan,scan,zeros(3,1));
            scan.components.mixtureWeight(scan.components.semanticName=="pole")=1e-6;
            scaled=localizationSupport.evaluateOverlapGradient(scan,scan,zeros(3,1));
            pole=[m.channels.name]=="pole";
            testCase.verifyLessThan(scaled.channels(pole).coefficient,m.channels(pole).coefficient);
            testCase.verifyEqual(scaled.channels(pole).score,m.channels(pole).score,AbsTol=1e-12);
        end
        function supportsSingletonAndRejectsInvalidCovariance(testCase)
            cloud=distributionRegistrationTest.exampleCloud();
            c=cloud.components;
            cloud.components=struct('mean',c.mean(1,:),'covariance',c.covariance(:,:,1), ...
                'semanticName',c.semanticName(1),'mixtureWeight',1,'numComponents',1);
            aligned=localizationSupport.evaluateOverlapGradient(cloud,cloud,zeros(3,1));
            testCase.verifyGreaterThan(aligned.score,0);
            testCase.verifyEqual(aligned.gradient,zeros(3,1),AbsTol=1e-12);
            cloud.components.covariance=[1 2;2 1];
            testCase.verifyError(@() mappingSupport.validateSemanticProbabilityCloud(cloud),'VehicleLocalization:InvalidCovariance');
        end
        function rejectsUnsupportedMapExport(testCase)
            map=struct('layers',struct());
            testCase.verifyError(@() temporalMapToProbabilityCloud(map), ...
                'VehicleLocalization:UnsupportedMapSchema');
            testCase.verifyError(@() queryTemporalStabilityGmmMap(map,[0 0]), ...
                'VehicleLocalization:UnsupportedMapSchema');
        end
    end
    methods (Static)
        function cloud=withZeroMassComponents(cloud)
            c=cloud.components;
            names=c.semanticName; names(end)="zeroMassOnly";
            cloud.components=struct('mean',[c.mean;c.mean+7], ...
                'covariance',cat(3,c.covariance,c.covariance), ...
                'semanticName',[c.semanticName;names], ...
                'mixtureWeight',[c.mixtureWeight;zeros(c.numComponents,1)], ...
                'numComponents',2*c.numComponents);
        end
        function cloud=exampleCloud()
            means=[-2 -1;0 0;2 1;4 -1;0 4;5 3];
            covariance=repmat([0.3 0.07;0.07 0.04],1,1,6);
            c=struct('mean',means,'covariance',covariance, ...
                'semanticName',["curb";"pole";"facade";"curb";"pole";"facade"], ...
                'mixtureWeight',ones(6,1)/6,'numComponents',6);
            c.repeatability=ones(c.numComponents,1);
            cloud=struct('components',c,'frameCalibration',lidarFrameCalibrationConfig());
        end
        function cloud=transform(cloud,pose)
            r=[cos(pose(3)) -sin(pose(3));sin(pose(3)) cos(pose(3))];
            cloud.components.mean=cloud.components.mean*r.'+pose(1:2);
            for k=1:cloud.components.numComponents
                cloud.components.covariance(:,:,k)=r*cloud.components.covariance(:,:,k)*r.';
            end
        end
    end
end
