classdef sourceWindowShapeTest < matlab.unittest.TestCase
% sourceWindowShapeTest Corroboration and weighted scatter of individual returns.
    methods (TestClassSetup)
        function paths(~),setupVehicleLocalization();end
    end
    methods (Test)
        function orthogonalPointSetsWithTheSameCentreDoNotConfirm(t)
            a=semanticScan([-.4 0 0;.4 0 0]);
            b=semanticScan([0 -.4 0;0 .4 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            cloud=localizationSupport.updateLocalizationSourceWindow(b,.1,[0 0 0],h);
            t.verifyEmpty(cloud.components.mean);
        end

        function subcellOverlapCrossesSupportAndOutputBoundaries(t)
            a=semanticScan([.49 .29 0]);b=semanticScan([.51 .31 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [cloud,~,d,now]=localizationSupport.updateLocalizationSourceWindow(b,.1,[0 0 0],h);
            t.verifyEqual(d.retainedReturnCount,2);
            t.verifyEqual(cloud.components.mean,[.49 .29;.51 .31],AbsTol=1e-14);
            t.verifyEqual(cloud.heightEvidence.available,[false;true]);
            t.verifyEqual(now.components.mean,b.xyz(1:2),AbsTol=1e-14);
        end

        function nearbyReturnsGetMoreSupportThanDistantOnes(t)
            a=semanticScan([0 0 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            near=localizationSupport.updateLocalizationSourceWindow(semanticScan([.02 0 0]),.1,[0 0 0],h);
            far=localizationSupport.updateLocalizationSourceWindow(semanticScan([.2 0 0]),.1,[0 0 0],h);
            t.verifyGreaterThan(near.components.temporalStability,far.components.temporalStability);
            t.verifyGreaterThan(far.components.temporalStability,0);
        end

        function uncertaintyGrowsTangentiallyWithRangeAndAge(t)
            a=semanticScan([3 0 0;30 0 0]);
            cfg=localizationSourceWindowConfig();
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg);
            short=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h,cfg);
            long=localizationSupport.updateLocalizationSourceWindow(a,.4,[0 0 0],h,cfg);
            S=long.components.covariance;
            t.verifyEqual(S(1,1,2),S(1,1,1),AbsTol=1e-13);
            t.verifyGreaterThan(S(2,2,2),S(2,2,1));
            t.verifyGreaterThan(S(2,2,2),short.components.covariance(2,2,2));
            t.verifyLessThan(long.components.temporalStability,short.components.temporalStability);
            t.verifyLessThan(long.components.temporalStability(2),long.components.temporalStability(1));
            Q=.4*diag(cfg.translationStdMPerSqrtSecond^2+[0,30^2*cfg.yawStdRadPerSqrtSecond^2]);
            t.verifyEqual(S(:,:,2),.01*eye(2)+Q/2,AbsTol=1e-13);
        end

        function multipleReturnsDoNotAverageAwaySharedMotionError(t)
            a=semanticScan([12 0 1]);dense=semanticScan(repmat(a.xyz,100,1));
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            ref=localizationSupport.updateLocalizationSourceWindow(a,.2,[0 0 0],h);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(dense,0,[0 0 0],[]);
            actual=localizationSupport.updateLocalizationSourceWindow(dense,.2,[0 0 0],h);
            t.verifyEqual(actual.components.covariance,ref.components.covariance,AbsTol=1e-13);
        end

        function pooledScatterEqualsDirectWeightedPointMoments(t)
            cfg=localizationSourceWindowConfig();
            cfg.translationStdMPerSqrtSecond=0; cfg.yawStdRadPerSqrtSecond=0;
            % All positions lie on nodes. Repeated positions have unit overlap.
            a=semanticScan([-.3 -.3 1;.3 -.3 2;0 .3 3],ones(3,1),[1;.6;.7]);
            b=semanticScan([a.xyz;a.xyz(2,:)],ones(4,1),[.8;.9;.5;.9]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg);
            [actual,~,~,now]=localizationSupport.updateLocalizationSourceWindow(b,.1,[0 0 0],h,cfg);
            xy=[a.xyz(:,1:2);b.xyz(:,1:2)];
            n0=a.grid.occupancySaturationPointCount;
            w=[a.probability*(1-exp(-3/n0))/3;b.probability*(1-exp(-4/n0))/4];
            w=w/sum(w);
            mu=w.'*xy;delta=xy-mu;
            S=delta.'*diag(w)*delta+a.grid.regularizationVariance*eye(2);
            t.verifyEqual(actual.components.mean,mu,AbsTol=1e-13);
            t.verifyEqual(actual.components.covariance,S,AbsTol=1e-13);
            t.verifyEqual(now.heightEvidence.mean,b.probability.'*b.xyz/sum(b.probability),AbsTol=1e-13);
        end

        function repeatedGeometryOutweighsAnIntermittentFeature(t)
            a=semanticScan([1 0 0;5 0 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h);
            cloud=localizationSupport.updateLocalizationSourceWindow(semanticScan([1 0 0]),.2,[0 0 0],h);
            t.verifyEqual(cloud.components.detectionFrameCount,[3;2]);
            t.verifyGreaterThan(cloud.components.temporalStability(1),cloud.components.temporalStability(2));
        end

        function rejectsInvalidUncertaintyAndPitch(t)
            a=semanticScan([1 0 0]);cfg=localizationSourceWindowConfig();
            cfg.translationStdMPerSqrtSecond=-.1;
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg), ...
                'VehicleLocalization:InvalidWindowConfiguration');
            cfg=localizationSourceWindowConfig();cfg.supportPitchM=0;
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg), ...
                'VehicleLocalization:InvalidWindowConfiguration');
        end
    end
end
