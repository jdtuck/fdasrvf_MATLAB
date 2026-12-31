classdef JointFpcaTest < matlab.unittest.TestCase
    % JOINTFPCATEST Tests for the balance value C chosen by fdajpca

    properties
        warp
    end

    properties (TestParameter)
        log_der = {false, true}
        srvf = {false, true}
    end

    methods (TestClassSetup)
        function setupData(testCase)
            setup_paths;
            d = load('simu_data.mat');
            testCase.warp = fdawarp(d.f, d.t);
            testCase.warp = testCase.warp.time_warping();
        end
    end

    methods (Test)
        function testWeightIsNearOptimal(testCase, log_der)
            pca = fdajpca(testCase.warp, log_der);
            pca = pca.calc_fpca(0.99, 50, -1:1, false);

            % number of components for 99% when both parts weigh the same
            C0 = sqrt(sum(var(pca.qn1, 0, 2)) / sum(var(pca.vec, 0, 2)));
            s = svd(cov([pca.qn1; C0*pca.vec]'));
            k = find(cumsum(s) >= 0.99*sum(s), 1);

            best = truncError(pca, pca.C, k);
            for C = [0.01 0.1 1 10 100 3820]
                testCase.verifyLessThanOrEqual(best, 1.05*truncError(pca, C, k), ...
                    sprintf('C = %g', C));
            end
        end

        function testWeightIgnoresVerticalShift(testCase, log_der)
            pca = fdajpca(testCase.warp, log_der);
            pca = pca.calc_fpca(0.99, 50, -1:1, false);
            for shift = [-100 100]
                w = testCase.warp;
                w.f = w.f + shift;
                w.fn = w.fn + shift;
                pca1 = fdajpca(w, log_der);
                pca1 = pca1.calc_fpca(0.99, 50, -1:1, false);
                testCase.verifyEqual(pca1.C, pca.C, 'RelTol', 1e-3);
            end
        end

        function testAmplitudeIsRepresented(testCase, log_der, srvf)
            % With the old C the first component was all phase
            pca = fdajpca(testCase.warp, log_der);
            pca = pca.calc_fpca(0.99, 50, -1:1, srvf);
            share = sum(pca.U_q(:,1).^2) + sum(pca.U_q(:,2).^2);
            testCase.verifyGreaterThan(share, 0.1);
            testCase.verifyTrue(all(isfinite(pca.coef(:))));
        end

        function testDirectionsMoveFeaturesLikeTheData(testCase, log_der, srvf)
            t = linspace(0, 1, 101)';
            center = 0.4 + 0.05*zscore((1:15).^1.5);
            w = fdawarp(exp(-(t - center).^2/(2*0.08^2)), t);
            w = w.time_warping();
            pca = fdajpca(w, log_der);
            pca = pca.calc_fpca(0.99, 50, -1:1, srvf);
            p = polyfit(pca.coef(:,1), center(:), 1);
            expected = p(2) + p(1)*[-1 0 1]*sqrt(pca.latent(1));
            [~, i] = max(pca.f_pca(:,:,1));
            testCase.verifyEqual(t(i)', expected, 'AbsTol', 0.02);
        end

        function testGaussModelKeepsHeightLocationLink(testCase)
            t = linspace(0, 1, 101)';
            center = 0.4 + 0.05*zscore((1:15).^1.5);
            % taller bumps sit further to the right
            f = (1 + 4*(center - 0.4)).*exp(-(t - center).^2/(2*0.08^2));
            w = fdawarp(f, t);
            w = w.time_warping();
            s = rng;
            testCase.addTeardown(@() rng(s));
            rng(1);
            out = joint_gauss_model(w, 200, 0.99);
            [height, i] = max(out.ft);
            r = corrcoef(t(i), height);
            testCase.verifyGreaterThan(r(1,2), 0.9);
            % gams are warps from the original to the aligned samples: fs = ft(gams)
            for k = 1:200
                testCase.verifyEqual(interp1(t, out.ft(:,k), out.gams(:,k)), ...
                    out.fs(:,k), 'AbsTol', 0.05);
            end
        end

        function testNoPhaseVariability(testCase)
            w = testCase.warp;
            w.gam = repmat(linspace(0,1,size(w.fn,1))', 1, size(w.fn,2));
            pca = fdajpca(w, true);
            pca = pca.calc_fpca();
            testCase.verifyEqual(pca.C, 1);
        end
    end
end

function err = truncError(pca, C, k)
% error of the functions rebuilt from the first k joint components
g = [pca.qn1; C*pca.vec];
mu = mean(g, 2);
[U, S, V] = svd(g - mu, 'econ');
g = U(:,1:k)*S(1:k,1:k)*V(:,1:k)' + mu;
M = size(pca.qn1, 1);
t = linspace(0, 1, M);
f = pca.warp_data.f;
err = 0;
for i = 1:size(f,2)
    v = g(M+1:end,i)/C;
    if pca.log_der
        gam = h_to_gam(v);
    else
        gam = cumtrapz(t(:), exp_map(pca.mu_psi, v).^2);
        gam = gam/gam(end);
    end
    fhat = warp_f_gamma(g(1:M,i), invertGamma(gam(:)'), t);
    err = err + mean((fhat(:) - f(:,i)).^2);
end
end
