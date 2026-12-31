classdef ElasticLogisticTest < matlab.unittest.TestCase
    % ELASTICLOGISTICTEST Tests for elastic_logistic and elastic_mlogistic
    %   Each class of simulated functions has a different peak that is taller,
    %   and the functions are warped at random.

    properties (TestParameter)
        tmax = {1, 5};
    end

    methods (TestClassSetup)
        function setupPaths(~)
            setup_paths;
        end
    end

    methods (Test)
        function testLogistic(testCase, tmax)
            [f, y, t] = simulate(testCase, 2);
            y = 2*y - 3;
            time = tmax*t;
            model = elastic_logistic(f(:,1:30), y(1:30), time);
            [~, model] = evalc('model.calc_model(df=8, max_itr=2)');
            testCase.verifySize(model.b, [8 1]);
            out = checkModel(testCase, model, f, y, time);
            testCase.verifyTrue(all(ismember(out.y_labels, [-1 1])));
            testCase.verifyEqual(out.y_labels == 1, out.y_pred >= 0.5);
        end

        function testMultinomial(testCase, tmax)
            [f, y, t] = simulate(testCase, 3);
            time = tmax*t;
            model = elastic_mlogistic(f(:,1:30), y(1:30), time);
            [~, model] = evalc('model.calc_model(df=8, max_itr=2)');
            testCase.verifySize(model.alpha, [1 3]);
            testCase.verifySize(model.b, [8 3]);
            testCase.verifyEqual(model.beta, model.B*model.b, AbsTol=1e-10);
            out = checkModel(testCase, model, f, y, time);
            testCase.verifyEqual(sum(out.y_pred, 2), ones(20,1), AbsTol=1e-12);
        end

        function testMultinomialWarpsDoNotDependOnTimeRange(testCase)
            % the fit on [0,5] must warp as much as the fit on [0,1]
            [f, y, t] = simulate(testCase, 3);
            dev = zeros(1, 2);
            scale = [1 5];
            for k = 1:2
                model = elastic_mlogistic(f(:,1:12), y(1:12), scale(k)*t);
                [~, model] = evalc('model.calc_model(df=8, max_itr=1)');
                dev(k) = max(abs(model.gamma - t), [], 'all');
            end
            testCase.verifyGreaterThan(dev(1), 0.02);
            testCase.verifyEqual(dev(2), dev(1), RelTol=0.5);
        end
    end
end

function out = checkModel(testCase, model, f, y, time)
testCase.verifyEqual(model.gamma(1,:), zeros(1,30), AbsTol=1e-12);
testCase.verifyEqual(model.gamma(end,:), ones(1,30), AbsTol=1e-12);
testCase.verifyGreaterThanOrEqual(diff(model.gamma), -1e-10);

out = model.predict();
testCase.verifySize(out.y_labels, [30 1]);
testCase.verifyGreaterThan(out.PC, 0.9);

newdata = struct('f', f(:,31:50), 'time', time, 'y', y(31:50));
out = model.predict(newdata);
testCase.verifySize(out.y_labels, [20 1]);
testCase.verifyEqual(out.PC, mean(out.y_labels == y(31:50)'), AbsTol=1e-12);
testCase.verifyGreaterThan(out.PC, 0.7);
out2 = model.predict(rmfield(newdata, 'y'));
testCase.verifyTrue(isnan(out2.PC));
testCase.verifyEqual(out2.y_labels, out.y_labels);
end

function [f, y, t] = simulate(testCase, K)
s = rng(2);
testCase.addTeardown(@() rng(s));
M = 101;
n = 50;
t = linspace(0, 1, M)';
y = mod(0:n-1, K) + 1;
f = zeros(M, n);
for i = 1:n
    c = 0.1 + 0.5*rand;
    gam = (exp(c*t)-1)/(exp(c)-1);
    a = 1 + 0.2*randn(1,3);
    a(y(i)) = a(y(i)) + 1;
    f(:,i) = exp(-(gam-[.2 .5 .8]).^2/.006)*a';
end
end
