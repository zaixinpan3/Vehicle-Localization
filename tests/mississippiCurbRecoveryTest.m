classdef mississippiCurbRecoveryTest < matlab.unittest.TestCase
% Mississippi curb integration and standalone forest evaluation.
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function mississippiAliasUsesIdenticalCalibration(testCase)
            testCase.verifyEqual(perceptionConfig("Mississippi"),perceptionConfig("Missisipi"));
        end
        function singleChannelAndMatlabBackendAgree(testCase)
            frame=recordedFrame(testCase,900);cfg=perceptionConfig('Mississippi');all=perceiveFrame(frame,cfg);
            cfg.featureNames="curb";single=perceiveFrame(frame,cfg);cfg.executionBackend="matlab";fallback=perceiveFrame(frame,cfg);
            expected=all.candidates.pillarIndices{all.candidates.semanticNames=="curb"};
            testCase.verifyEqual(single.candidates.pillarIndices{1},expected);testCase.verifyEqual(fallback.candidates.pillarIndices{1},expected);
        end
        function emptyMississippiInputStaysEmpty(testCase)
            p=perceiveFrame(struct('x',NaN,'y',NaN,'z',NaN),perceptionConfig('Mississippi'));
            testCase.verifyTrue(all(cellfun(@isempty,p.candidates.pillarIndices)));
        end
        function probabilityForestPreservesFloat32Splits(testCase)
            model=smallForest();features=[NaN;.5;.50000001;1];
            testCase.verifyEqual(scoreSemanticPillarModel(features,model,.5),[.2;.2;.2;.8]);
        end
        function existingForestConsensusStillVetoesDisagreement(testCase)
            model=smallForest();model.kind="forestNeighborConsensus";
            model.neighborCenter=0;model.neighborScale=1;model.neighborVectors=[0;1];
            model.neighborPositive=[false;false];model.neighborCount=1;model.neighborThreshold=1;
            testCase.verifyEqual(scoreSemanticPillarModel([0;1],model,.5),[.2;0]);
        end
    end
end
function model=smallForest()
    model=struct('kind',"probabilityForest",'featureNames',"one",'featureScale',1e8, ...
        'roots',1,'feature',[1;0;0],'threshold',[.5;0;0],'left',[2;0;0], ...
        'right',[3;0;0],'value',[0;.2;.8],'leaf',[false;true;true]);
end
function [frame,root]=recordedFrame(testCase,index)
    root=setupVehicleLocalization();file=fullfile(root,'data','processed','MissisipiPointClouds.mat');
    testCase.assumeTrue(isfile(file));frame=loadPointCloudFrame(file,index);
end
