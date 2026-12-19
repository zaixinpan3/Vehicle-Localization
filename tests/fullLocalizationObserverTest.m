classdef (SharedTestFixtures={freshObserverGainsFixture}) fullLocalizationObserverTest < matlab.unittest.TestCase
% fullLocalizationObserverTest Public dual-source and missing-data contracts.
    properties (TestParameter)
        sourceMode={"both","gnss","lidar","none"}
    end
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function exactMotionSurvivesEachAvailabilityMode(testCase,sourceMode)
            f=fixture(4,sourceMode);r=run(f);
            testCase.verifyEqual(r.position,f.truth(:,1:2),AbsTol=1e-9);
            testCase.verifyEqual(r.heading,f.truth(:,3),AbsTol=1e-10);
        end
        function bothPositionResidualsActOnTheSameState(testCase)
            f=fixture(1,"both");f.data.gnss.position(:,2)=1;f.data.lidar.pose(:,2)=-1;
            r=run(f);c=r.diagnostics.positionCorrection(2,:);
            testCase.verifyGreaterThan(c(2),0);testCase.verifyLessThan(c(4),0);
            testCase.verifyEqual(r.diagnostics.gnssPoseValid & r.diagnostics.lidarValid,true(size(r.time)));
        end
        function invalidNanPayloadImmediatelyWithdrawsTheSource(testCase)
            f=fixture(2,"both");f.data.gnss.valid(6:end)=false;
            f.data.gnss.position(6:end,:)=NaN;f.data.gnss.information(:,:,6:end)=NaN;
            r=run(f);ix=r.time>=.5;
            testCase.verifyEqual(~r.diagnostics.gnssPoseValid(ix) & r.diagnostics.lidarValid(ix),true(nnz(ix),1));
            testCase.verifyEqual(r.diagnostics.positionCorrection(ix,1:2),zeros(nnz(ix),2));
        end
        function unalignedPacketsCannotSelectAnotherRuntime(testCase)
            f=fixture(2,"gnss");f.data.gnss=trimSource(f.data.gnss,1);
            testCase.verifyError(@()run(f),'VehicleLocalization:SynchronousInputsRequired');
        end
        function futureMeasurementsCannotChangeThePast(testCase)
            f=fixture(4,"both");a=run(f);
            f.data.gnss.position(f.data.gnss.time>2,:)=100;
            f.data.lidar.pose(f.data.lidar.time>2,:)=100;b=run(f);
            testCase.verifyEqual(a.z(a.time<=2,:),b.z(b.time<=2,:));
        end
        function oppositeSourcesCanAlternateEveryFrame(testCase)
            f=fixture(4,"both");f.data.gnss.valid(2:2:end)=false;f.data.lidar.valid(1:2:end)=false;
            r=run(f);
            testCase.verifyEqual(r.position,f.truth(:,1:2),AbsTol=1e-9);
            testCase.verifyTrue(all(xor(r.diagnostics.gnssPoseValid,r.diagnostics.lidarValid)));
        end
        function completeGnssPoseCorrectsHeadingAtRest(testCase)
            f=fixture(4,"gnss");f.data.highRate.longitudinalSpeed(:)=0;
            f.data.gnss.position(:)=0;f.cfg.initialState(:)=0;f.cfg.initialState(7)=.2;
            r=run(f);
            K=r.observer.continuousDesign.linearOutputGain(7:8,3:4);
            step=(eye(2)+.1*(K-[0,1;0,0]))\eye(2);
            expected=[.2;0];
            for j=2:numel(r.time)
                expected(:,j)=step*expected(:,j-1);
            end
            testCase.verifyEqual([r.heading,r.yawRate],expected.',AbsTol=1e-12);
            testCase.verifyFalse(r.diagnostics.allTheoremHypothesesVerified);
        end
        function publicEntryIsDeterministic(testCase)
            f=turnFixture(4);f.data=rmfield(f.data,'lidar');r=run(f);
            direct=runFullLocalizationObserver(f.data,f.cfg,LateralInputs=f.lateral);
            testCase.verifyEqual(r,direct);
        end
        function invalidGnssDoesNotEraseLidarHeading(testCase)
            f=fixture(8,"lidar");f.cfg.initialState(7)=.1;r=run(f);
            testCase.verifyLessThan(abs(r.heading(end)),1e-4*abs(f.cfg.initialState(7)));
            testCase.verifyEqual(r.diagnostics.lidarValid,true(size(r.time)));
        end
        function upstreamRateStillCorrectsDuringAPoseOutage(testCase)
            f=fixture(8,"both");mask=f.data.lidar.time>=2 & f.data.lidar.time<4;
            f.data.lidar.valid(mask)=false;f.data.gnss.valid(mask)=false;
            f.lateral.velocityValid=~mask;
            f.lateral.yawRate(mask)=.02;r=run(f);
            outage=r.time>=2 & r.time<4;
            testCase.verifyEqual(r.diagnostics.gnssPoseValid(outage) | r.diagnostics.lidarValid(outage),false(nnz(outage),1));
            gain=f.cfg.invariantDesign.verification.yawRateGainPerSecond;
            % The acceleration rows stay active during the pose outage.
            % The heading block couples their implicit increment into yaw rate.
            dt=[0;diff(r.time)];indices=find(outage);expected=zeros(size(indices));
            rate=r.yawRate(indices(1)-1);
            for j=1:numel(indices)
                i=indices(j);
                motion=r.diagnostics.invariantOutputs{i}.normalizedCorrection;
                rate=(rate+.02*gain*dt(i)+f.cfg.invariantObserver.theta^2*motion(8))/(1+gain*dt(i));
                expected(j)=rate;
            end
            testCase.verifyEqual(r.yawRate(outage),expected,AbsTol=1e-12);
            testCase.verifyGreaterThan(max(r.heading(outage)),0);
        end
        function delayedPacketsAreRejectedExplicitly(testCase)
            f=fixture(1,"both");f.data.gnss.delay=.1;
            testCase.verifyError(@() run(f),'VehicleLocalization:FullZeroDelayRequired');
        end
        function indefiniteValidPacketIsRejected(testCase)
            f=fixture(1,"both");f.data.lidar.information(3,3,1)=-1;
            testCase.verifyError(@() run(f),'VehicleLocalization:InvalidFullSource');
        end
        function missingInitialPositionNeedsExplicitInitialization(testCase)
            f=fixture(1,"none");f.cfg.initialState=[];
            testCase.verifyError(@() run(f),'VehicleLocalization:FullInitializationRequired');
        end
        function missingIssDomainCannotBypassDesign(testCase)
            f=fixture(1,"both");f.cfg=rmfield(f.cfg,'iss');
            testCase.verifyError(@()run(f),'VehicleLocalization:MissingFullIssDomain');
        end
        function uncertifiedGainsCannotReachNumericalIntegration(testCase)
            f=fixture(1,"lidar");f.cfg.invariantDesign.P=100*f.cfg.invariantDesign.P;
            testCase.verifyError(@()run(f),'VehicleLocalization:InfeasibleInvariantDesign');
        end
    end
end

function f=fixture(duration,mode)
    t=(0:.1:duration).';n=numel(t);zero=zeros(n,1);m=t;
    high=struct('time',t,'longitudinalSpeed',8+zero,'longitudinalAcceleration',zero, ...
        'lateralAcceleration',zero,'yawRate',zero);
    lateral=struct('time',t,'lateralVelocity',zero,'yawRate',zero,'sideSlipAngleRate',zero);
    gnss=struct('time',m,'heading',zeros(size(m)),'position',[8*m,zeros(size(m))],'information',repmat(1e6*eye(2),1,1,numel(m)), ...
        'valid',true(size(m)),'delay',0);
    lidar=struct('time',m,'pose',[8*m,zeros(numel(m),2)],'information',repmat(1e6*eye(3),1,1,numel(m)), ...
        'valid',true(size(m)),'delay',0);
    data=struct('highRate',high);
    if ismember(mode,["gnss","both"]),data.gnss=gnss;end
    if ismember(mode,["lidar","both"]),data.lidar=lidar;end
    cfg=freshObserverTestConfig();
    cfg.gnss.outputPoint=struct('bodyOffset',[0;0],'bodyCovariance',zeros(2),'headingStdRad',0);
    cfg.initialState=[0;8;0;0;0;0;0];
    cfg=freshObserverTestConfig(cfg);
    f=struct('data',data,'lateral',lateral,'cfg',cfg,'truth',[8*t,zero,zero]);
end

function r=run(f)
    r=syntheticObserver.run(f.data,f.cfg,LateralInputs=f.lateral);
end

function s=trimSource(s,count)
    s.time=s.time(1:count);s.valid=s.valid(1:count);s.position=s.position(1:count,:);
    s.information=s.information(:,:,1:count);
end

function f=turnFixture(duration)
    f=fixture(duration,"both");t=f.data.highRate.time;m=f.data.lidar.time;r=.2;v=8;
    f.lateral.yawRate(:)=r;f.data.highRate.yawRate(:)=r;f.data.highRate.lateralAcceleration(:)=v*r;
    f.truth=[v/r*sin(r*t),v/r*(1-cos(r*t)),r*t];
    f.data.lidar.pose=[v/r*sin(r*m),v/r*(1-cos(r*m)),r*m];
    f.data.gnss.heading=r*m;f.data.gnss.position=f.data.lidar.pose(:,1:2);f.cfg.initialState=[0;v;0;0;0;v*r;0];
end
