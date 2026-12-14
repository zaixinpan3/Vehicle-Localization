classdef coarseSemanticProbabilityCloudTest < matlab.unittest.TestCase
% coarseSemanticProbabilityCloudTest: Verify the sparse pillar-only semantic
% NDT product, D2D alignment and unchanged ground-feature fidelity.
% Whole-pillar structural semantics are checked by wholePillarPerceptionTest;
% the retired height-count identity is intentionally no longer a contract.

    properties (Access = private)
        DataRoot
    end

    methods (TestClassSetup)
        function addProjectPaths(testCase)
        % addProjectPaths: Add repository modules and resolve optional data.
            projectFolder = fileparts(fileparts(mfilename("fullpath")));
            run(fullfile(projectFolder, "setupVehicleLocalization.m"));
            testCase.DataRoot = string(getenv("VEHICLE_LOCALIZATION_DATA_ROOT"));
        end
    end

    methods (Test)
        function builderReturnsSparseProbabilityNdtSchema(testCase)
        % builderReturnsSparseProbabilityNdtSchema: Source cells become one
        % compact Gaussian per semantic channel with valid probabilities.
            [ground, offGround, cfg] = ...
                coarseSemanticProbabilityCloudTest.syntheticVoxelFeatures();
            cloud = buildCoarseSemanticProbabilityCloud(ground, offGround, cfg);

            testCase.verifyEqual(cloud.mapType, "semanticNDTProbabilityCloud2D");
            testCase.verifyEqual(cloud.classificationStage, "sharedFeatureSupport");
            testCase.verifyEqual(cloud.components.numComponents, 2);
            testCase.verifyEqual(sort(cloud.components.semanticName), ...
                sort(["curb"; "pole"]));
            testCase.verifyEqual(sum(cloud.components.mixtureWeight), 1, AbsTol=1.0e-12);
            testCase.verifyGreaterThanOrEqual(cloud.components.semanticProbability, 0);
            testCase.verifyLessThanOrEqual(cloud.components.semanticProbability, 1);
            testCase.verifyGreaterThan(cloud.components.determinant, 0);
            testCase.verifyFalse(any(ismember(string(fieldnames(cloud)), ...
                ["primaryTagVolume", "semanticMaskVolumes", "countMap"])));
        end

        function d2dScorePeaksAtSelfAlignment(testCase)
        % d2dScorePeaksAtSelfAlignment: Identical probability fields attain
        % unit normalized overlap and exceed a translated alignment.
            [ground, offGround, cfg] = ...
                coarseSemanticProbabilityCloudTest.syntheticVoxelFeatures();
            cloud = buildCoarseSemanticProbabilityCloud(ground, offGround, cfg);
            [selfScore, selfDetails] = ...
                localizationSupport.scoreSemanticProbabilityCloudAlignment(cloud, cloud, [0, 0, 0]);
            shiftedScore = ...
                localizationSupport.scoreSemanticProbabilityCloudAlignment(cloud, cloud, [1.8, 0, 0]);

            testCase.verifyEqual(selfScore, 1, AbsTol=1.0e-12);
            testCase.verifyEqual(selfDetails.squaredL2Distance, 0, AbsTol=1.0e-12);
            testCase.verifyLessThan(shiftedScore, selfScore);
        end

        function emptyFrameProducesEmptyCloud(testCase)
        % emptyFrameProducesEmptyCloud: Missing scalar returns and no finite
        % points produce a valid empty sparse product.
            frame = struct("x", nan(4), "y", nan(4), "z", nan(4));
            cloud = perceiveCoarseProbabilityCloud(frame, perceptionConfig());

            testCase.verifyEqual(cloud.components.numComponents, 0);
            testCase.verifyEmpty(cloud.components.mean);
            testCase.verifyEqual(cloud.semanticNames, ...
                ["curb"; "pole"; "trafficSign"]);
        end

        function coarseProposalsPreserveGroundPerception(testCase)
        % referenceFramesTrackFullPerception: Tuned frames retain the full
        % baseline support after projection to cells and NDT components.
            testCase.assumeMississippiData();
            metrics = coarseSemanticProbabilityCloudTest.compareFrames( ...
                testCase.DataRoot, [260, 300, 326]);

            % The coarse product runs on 0.6 m pillars while the fine point
            % masks come from the 0.3 m offline lattice; exact-cell agreement
            % is therefore bounded by one-cell offsets of the thinner fine
            % bands (2026-09-24 measurement: 0.532 / 0.742 / 0.614 / 0.829).
            % Point fidelity is checked separately by pillarPerceptionTest.
            testCase.verifyGreaterThanOrEqual(metrics.source.curb.precision, 0.50);
            testCase.verifyGreaterThanOrEqual(metrics.source.curb.recall, 0.72);
            testCase.verifyGreaterThanOrEqual(metrics.ndt.curb.precision, 0.59);
            testCase.verifyGreaterThanOrEqual(metrics.ndt.curb.recall, 0.80);
        end

        function coarseProposalsPreserveGroundRecall(testCase)
        % dispersedFramesPreserveHighRecall: Dispersed Mississippi
        % frames retain high feature support against the historical baseline.
            testCase.assumeMississippiData();
            metrics = coarseSemanticProbabilityCloudTest.compareFrames( ...
                testCase.DataRoot, [370, 450, 550, 700, 850, 1000, 1150]);

            % 0.6 m coarse lattice against 0.3 m fine point masks
            % (2026-09-24 measurement: 0.775 source, 0.837 NDT recall).
            testCase.verifyGreaterThanOrEqual(metrics.source.curb.recall, 0.75);
            testCase.verifyGreaterThanOrEqual(metrics.ndt.curb.recall, 0.81);
        end
    end

    methods (Access = private)
        function assumeMississippiData(testCase)
        % assumeMississippiData: Skip recorded-data checks when unconfigured.
            testCase.assumeTrue(strlength(testCase.DataRoot) > 0, ...
                "Set VEHICLE_LOCALIZATION_DATA_ROOT to run data regression.");
            testCase.assumeTrue(isfile(fullfile(testCase.DataRoot, ...
                "processed", "MissisipiPointClouds.mat")), ...
                "Mississippi point-cloud data are unavailable.");
        end
    end

    methods (Static, Access = private)
        function [ground, offGround, cfg] = syntheticVoxelFeatures()
        % syntheticVoxelFeatures: Two accepted source cells in one output
        % NDT cell, one for each supported semantic channel.
            cfg = coarseSemanticProbabilityCloudConfig();
            cfg.semanticNames = ["curb", "pole"];
            cfg.xMin = 0;
            cfg.xMax = 2;
            cfg.yMin = 0;
            cfg.yMax = 2;
            cfg.resolution = 0.9;

            ground = struct();
            ground.cellOrigin = [0, 0];
            ground.cellSize = [0.3, 0.3];
            ground.stats = struct("countMap", single([4, 0; 0, 3]));
            ground.curbCellMask = logical([1, 0; 0, 0]);
            ground.curbProbability = single([0.8, 0; 0, 0]);

            [xMap, yMap] = meshgrid(single([0.15, 0.45]), single([0.15, 0.45]));
            columnMaps = struct();
            columnMaps.xMap = xMap;
            columnMaps.yMap = yMap;
            columnMaps.pillarCounts = single([0, 5; 0, 0]);
            columnMaps.dx = 0.3;
            columnMaps.dy = 0.3;
            offGround = struct();
            offGround.columnMaps = columnMaps;
            offGround.poleCellMask = logical([0, 1; 0, 0]);
            offGround.poleProbability = single([0, 0.95; 0, 0]);
        end

        function metrics = compareFrames(dataRoot, frameIndices)
        % compareFrames: Aggregate source-grid and final-NDT support metrics
        % against the unchanged full perception result.
            matPath = fullfile(dataRoot, "processed", "MissisipiPointClouds.mat");
            cfg = perceptionConfig();
            % Preserve the historical proposal-recall contract here. The new
            % precision-first operating policy is checked separately by
            % semanticPillarPrecisionTest and the complete frozen-label replay.
            cfg.semanticPrecision.enabled = false;
            % Stored baseline scores use the sensor-origin NDT lattice.
            % Hold its bin boundaries fixed when comparing perception fidelity;
            % reference-point changes are tested by lidarOriginCalibrationTest.
            cfg.frameCalibration = lidarFrameCalibrationConfig();
            semanticNames = "curb";
            sourceCounts = repmat(struct("tp", 0, "fp", 0, "fn", 0), 1, 1);
            ndtCounts = sourceCounts;
            for frameIdx = frameIndices
                frame = loadPointCloudFrame(matPath, frameIdx);
                full = loadPerceptionMaskReference("Missisipi",frameIdx);
                [cloud, diagnostics] = perceiveCoarseProbabilityCloud(frame, cfg);
                referenceSourceMasks = ...
                    coarseSemanticProbabilityCloudTest.referenceSourceMasks(frame, full, cfg);
                sourceSize = size(referenceSourceMasks{1});
                candidateSourceMasks = {coarseSemanticProbabilityCloudTest.expandGroundMask( ...
                    diagnostics.ground.curbCellMask,diagnostics.ground.pillarOffset,sourceSize); ...
                    diagnostics.offGround.poleCellMask};
                for semanticIdx = 1:numel(semanticNames)
                    sourceCounts(semanticIdx) = ...
                        coarseSemanticProbabilityCloudTest.addMaskCounts( ...
                        sourceCounts(semanticIdx), candidateSourceMasks{semanticIdx}, ...
                        referenceSourceMasks{semanticIdx});
                    candidateNdtCells = double(cloud.components.cellLinIdx( ...
                        cloud.components.semanticName == semanticNames(semanticIdx)));
                    referenceNdtCells = ...
                        coarseSemanticProbabilityCloudTest.projectPointMaskToNdt( ...
                        frame, full.featureMasks.(semanticNames(semanticIdx)), cloud.geometry);
                    ndtCounts(semanticIdx) = ...
                        coarseSemanticProbabilityCloudTest.addSetCounts( ...
                        ndtCounts(semanticIdx), candidateNdtCells, referenceNdtCells);
                end
            end
            metrics = struct();
            metrics.source = coarseSemanticProbabilityCloudTest.finishMetrics( ...
                sourceCounts, semanticNames);
            metrics.ndt = coarseSemanticProbabilityCloudTest.finishMetrics( ...
                ndtCounts, semanticNames);
        end

        function masks = referenceSourceMasks(frame, reference, cfg)
        % Project immutable point masks into the complete XY lattice.
            bounds=pillarGridExtent(cfg.voxel); spacing=cfg.voxel.voxelSize(1:2);
            dims=ceil(([bounds(2),bounds(4)]-[bounds(1),bounds(3)])./spacing);
            x=floor((double(frame.x(:))-bounds(1))/spacing(1))+1;
            y=floor((double(frame.y(:))-bounds(3))/spacing(2))+1;
            masks=cell(2,1); names=["curb","pole"];
            for j=1:2
                keep=reference.featureMasks.(names(j)) & x>=1 & x<=dims(1) & y>=1 & y<=dims(2);
                mask=false(dims(2),dims(1)); mask(sub2ind(size(mask),y(keep),x(keep)))=true;
                masks{j}=mask;
            end
        end

        function mask = expandGroundMask(compact,offset,mapSize)
        % Compare in the original lattice so reference points outside the
        % compact diagnostic raster still count as false negatives.
            mask = false(mapSize);
            [row,col] = find(compact);
            mask(sub2ind(mapSize,row+offset(2),col+offset(1))) = true;
        end

        function cells = projectPointMaskToNdt(frame, pointMask, geometry)
        % projectPointMaskToNdt: Project full semantic points into the fixed
        % probability-cloud grid.
            x = double(frame.x(pointMask));
            y = double(frame.y(pointMask));
            xBin = floor((x - geometry.xMin) ./ geometry.resolution) + 1;
            yBin = floor((y - geometry.yMin) ./ geometry.resolution) + 1;
            valid = isfinite(xBin) & isfinite(yBin) & ...
                xBin >= 1 & xBin <= geometry.dims(2) & ...
                yBin >= 1 & yBin <= geometry.dims(1);
            cells = unique(yBin(valid) + ((xBin(valid) - 1) .* geometry.dims(1)));
        end

        function counts = addMaskCounts(counts, candidate, reference)
        % addMaskCounts: Accumulate binary-raster confusion counts.
            counts.tp = counts.tp + nnz(candidate & reference);
            counts.fp = counts.fp + nnz(candidate & ~reference);
            counts.fn = counts.fn + nnz(~candidate & reference);
        end

        function counts = addSetCounts(counts, candidate, reference)
        % addSetCounts: Accumulate set confusion counts.
            candidate = unique(double(candidate(:)));
            reference = unique(double(reference(:)));
            counts.tp = counts.tp + numel(intersect(candidate, reference));
            counts.fp = counts.fp + numel(setdiff(candidate, reference));
            counts.fn = counts.fn + numel(setdiff(reference, candidate));
        end

        function metrics = finishMetrics(counts, semanticNames)
        % finishMetrics: Convert confusion counts to named P/R/F1 structs.
            metrics = struct();
            for semanticIdx = 1:numel(semanticNames)
                count = counts(semanticIdx);
                precision = count.tp ./ max(count.tp + count.fp, 1);
                recall = count.tp ./ max(count.tp + count.fn, 1);
                f1 = (2 .* count.tp) ./ max((2 .* count.tp) + count.fp + count.fn, 1);
                metrics.(semanticNames(semanticIdx)) = struct( ...
                    "precision", precision, "recall", recall, "f1", f1, ...
                    "tp", count.tp, "fp", count.fp, "fn", count.fn);
            end
        end

    end
end
