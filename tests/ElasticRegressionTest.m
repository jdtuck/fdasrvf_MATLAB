classdef ElasticRegressionTest < matlab.unittest.TestCase
    % ELASTICREGRESSIONTEST Tests for elastic_regression on simulated data

    properties
        f
        y
        t
    end

    methods (TestClassSetup)
        function simulate(testCase)
            % y = 1 + <q, beta>, then f is warped at random and y is not
            setup_paths;
            s = rng(5);
            testCase.addTeardown(@() rng(s));
            M = 101;
            n = 40;
            tt = linspace(0, 1, M)';
            F = sqrt(2)*[sin(2*pi*tt) cos(2*pi*tt) sin(4*pi*tt) cos(4*pi*tt)];
            q = F*randn(4, n);
            testCase.y = 1 + trapz(tt, q.*(F*[1;-.5;.7;.3]))';
            testCase.f = zeros(M, n);
            for i = 1:n
                c = 0.1 + 0.5*rand;
                gam = (exp(c*tt)-1)/(exp(c)-1);
                testCase.f(:,i) = interp1(tt, cumtrapz(tt, q(:,i).*abs(q(:,i))), gam, 'spline');
            end
            testCase.t = tt;
        end
    end

    properties (TestParameter)
        tmax = {1, 5};
    end

    methods (Test)
        function testFitAndPredict(testCase, tmax)
            time = tmax*testCase.t;
            tr = 1:30;
            te = 31:40;
            model = elastic_regression(testCase.f(:,tr), testCase.y(tr)', time);
            [~, model] = evalc('model.calc_model(0, df=8, max_itr=3)');

            % every function is warped, not only the first
            testCase.verifyGreaterThan(max(abs(diff(model.gamma, 2))), 0);
            testCase.verifyEqual(model.gamma(1,:), zeros(1,30), AbsTol=1e-12);
            testCase.verifyEqual(model.gamma(end,:), ones(1,30), AbsTol=1e-12);
            testCase.verifyGreaterThanOrEqual(diff(model.gamma), -1e-10);

            % warping lowers the training error
            testCase.verifyLessThan(model.SSE(end), 1e-2*model.SSE(1));

            out = model.predict();
            sst = sum((testCase.y(tr)-mean(testCase.y(tr))).^2);
            testCase.verifyLessThan(out.SSE, 0.05*sst);

            % predictions use the aligned srvfs and beta of the model
            ip = trapz(time, model.qn.*model.beta)';
            testCase.verifyEqual(out.y_pred, model.alpha + ip, AbsTol=1e-10);

            newdata = struct('f', testCase.f(:,te), 'time', time, 'y', testCase.y(te)');
            out = model.predict(newdata);
            testCase.verifySize(out.y_pred, [10 1]);
            testCase.verifyEqual(out.SSE, sum((testCase.y(te)-out.y_pred).^2), RelTol=1e-12);
            out = model.predict(rmfield(newdata, 'y'));
            testCase.verifyTrue(isnan(out.SSE));
        end
    end
end
