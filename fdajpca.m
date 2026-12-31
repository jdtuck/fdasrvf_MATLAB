classdef fdajpca
    %fdajpca A class to provide a joint fPCA
    % -------------------------------------------------------------------------
    % This class provides joint fPCA using the
    % SRVF framework
    %
    % Usage:  obj = fdajpca(warp_data)
    %
    % where:
    %   warp_data - fdawarp object of aligned data
    %
    %
    % fdajpca Properties:
    %   warp_data - fdawarp class with alignment data
    %   q_pca - srvf principal directions
    %   f_pca - f principal directions
    %   latent - latent values
    %   coef - prinicapl coefficients
    %   id - point used for f(0)
    %   mqn - mean srvf
    %   U - eigenvectors
    %   U_q - eigenvectors of function 
    %   U_h - eigenvectors of warping
    %   vec - vector space rep of warping
    %   no  - number of principal coefficients
    %   qn1 - representation of functions in srvf or not 
    %   U1  - eigenvectors of sub
    %   Uz  - eigenvectors of sub
    %   mv  - mean of vector rep
    %   C - scaling value
    %   stds - geodesic directions
    %   new_coef - principal coefficients of new data
    %   new_g - g of new data
    %   srvf - srvf space used
    %   log_der - log-derivative transform used
    %
    %
    % fdajpca Methods:
    %   fdajpca - class constructor
    %   calc_fpca - perform vertical fPCA
    %   plot - plot results and functions in object
    %
    %
    % Author :  J. D. Tucker (JDT) <jdtuck AT sandia.gov>
    % Date   :  18-Mar-2018
    
    properties
        warp_data % fdawarp class with alignment data
        q_pca     % srvf principal directions
        f_pca     % f principal directions
        latent    % latent values
        coef      % prinicapl coefficients
        id        % point used for f(0)
        mqn       % mean srvf
        U         % eigenvectors
        U_q       % eigenvectors of function 
        U_h       % eigenvectors of warping
        mu_psi    % mean of warping in sphere or vector space
        vec       % vector space rep of warping
        no        % number of principal coefficients
        qn1       % representation of functions in srvf or not 
        U1        % eigenvectors of sub
        Uz        % eigenvectors of sub
        mv        % mean of vector rep
        C         % scaling value
        stds      % geodesic directions
        new_coef  % principal coefficients of new data 
        new_h     % vec rep of gamma of new data
        new_qn1   % qn rep of new data
        srvf      % srvf space used
        log_der   % log-derivative transform used
    end
    
    methods
        function obj = fdajpca(fdawarp, log_der)
            %fdajpca Construct an instance of this class
            % Input:
            %   fdawarp: fdawarp class
            arguments
                fdawarp
                log_der = false
            end
            if (isempty(fdawarp.fn))
                error('Please align fdawarp class using time_warping!');
            end
            obj.warp_data = fdawarp;
            obj.log_der = log_der;
        end
        
        function obj = calc_fpca(obj,var_exp,id,stds,srvf)
            % CALC_FPCA Joint Functional Principal Component Analysis
            % -------------------------------------------------------------------------
            % This function calculates joint functional principal component analysis
            % on aligned data
            %
            % Usage: obj.calc_fpca(var_exp)
            %        obj.calc_fpca(var_exp,id)
            %
            % Inputs:
            % warp_data: struct from time_warping of aligned data
            % var_exp: compute no based on value percent variance explained (default = 0.99)
            % id: point to use for f(0) (default = midpoint)
            % stds: number of standard deviations along geodesic to compute
            %       (default = -2:2)
            % srvf: use srvf (default = T)
            %
            % Output:
            % fdajpca object
            arguments
                obj
                var_exp=0.99;
                id = round(length(obj.warp_data.time)/2);
                stds = -2:2;
                srvf = true;
            end

            if var_exp > 1
                error('var_exp is greater than 1')
            end
          
            obj.id = id;
            fn = obj.warp_data.fn;
            time = obj.warp_data.time;
            qn = obj.warp_data.qn;
            gam = obj.warp_data.gam;

            [M, ~] = size(qn);
            
            % set up for fPCA in q-space
            mq_new = mean(qn,2);
            if srvf
                m_new = sign(fn(id,:)).*sqrt(abs(fn(id,:)));  % scaled version
                obj.mqn = [mq_new; mean(m_new)];
                obj.qn1 = [qn; m_new];
            else
                obj.mqn = mean(fn, 2);
                obj.qn1 = fn;
            end
            
            % calculate vector space of warping functions
            if obj.log_der
                obj.vec = gam_to_h(gam);
                obj.mu_psi = mean(obj.vec, 2);
            else
                [obj.mu_psi,~,~,obj.vec] = SqrtMean(gam);
            end
            
            % joint fPCA
            obj.C = choose_C(obj.qn1, obj.vec, time, id, obj.mu_psi, srvf, obj.log_der, var_exp);
            
            [cz, Psi_q, Psi_h, sz, obj.U, Uh, obj.Uz] = jointfPCAd(obj.qn1, obj.vec, obj.C, var_exp);
            
            vc = obj.C*obj.vec;
            obj.mv = mean(vc, 2);

            obj.no = size(cz,2);
            % geodesic paths
            obj.stds = stds;
            obj.q_pca = zeros(M, length(stds), obj.no);
            obj.f_pca = zeros(M, length(stds), obj.no);
            
            for j = 1:obj.no
                for i = 1:length(stds)
                    qhat = obj.mqn + Psi_q(:,j) * stds(i)*sqrt(sz(j));
                    vechat = Psi_h(:,j) * (stds(i)*sqrt(sz(j)))/obj.C;
                    if obj.log_der
                        vechat = vechat + obj.mu_psi; % mean of vec
                    end
                    if srvf
                        if obj.log_der
                            gamhat = h_to_gam(vechat);
                        else
                            psihat = exp_map(obj.mu_psi,vechat);
                            gamhat = cumtrapz(linspace(0,1,M), psihat.*psihat);
                        end
                        gamhat = (gamhat - min(gamhat))/(max(gamhat)-min(gamhat));
                        if (sum(vechat)==0)
                            gamhat = linspace(0,1,M);
                        end
                        % fn(t) = f(gam(t)), so the inverse maps back to f
                        gamhat = invertGamma(gamhat);
                        
                        fhat = cumtrapzmid(time, qhat(1:M).*abs(qhat(1:M)),sign(qhat(M+1)).*(qhat(M+1)^2), id);
                        obj.f_pca(:,i,j) = warp_f_gamma(fhat, gamhat, linspace(0,1,M));
                        obj.q_pca(:,i,j) = warp_q_gamma(qhat(1:M), gamhat, linspace(0,1,M));
                    else
                        if obj.log_der
                            gamhat = h_to_gam(vechat);
                        else
                            psihat = exp_map(obj.mu_psi,vechat);
                            gamhat = cumtrapz(linspace(0,1,M), psihat.*psihat);
                        end
                        gamhat = (gamhat - min(gamhat))/(max(gamhat)-min(gamhat));
                        if (sum(vechat)==0)
                            gamhat = linspace(0,1,M);
                        end
                        % fn(t) = f(gam(t)), so the inverse maps back to f
                        gamhat = invertGamma(gamhat);
                        
                        obj.f_pca(:,i,j) = warp_f_gamma(qhat, gamhat, linspace(0,1,M));
                        obj.q_pca(:,i,j) = f_to_srvf(obj.f_pca(:,i,j), linspace(0,1,M));
                    end
                end
            end
            
            obj.coef = cz(:, 1:obj.no);
            obj.srvf = srvf;
            obj.latent = sz(1:obj.no);
            obj.U_q = Psi_q;
            obj.U_h = Psi_h;
            obj.U1 = Uh;
            
        end

        function obj = project(obj, f)
            % PROJECT Project new data onto fPCA basis
            % -------------------------------------------------------------------------
            % This function project new data onto fPCA basis
            %
            % Usage: obj.project(f)
            %        obj.calc_fpca(no,id)
            %
            % Inputs:
            % f:  array (MxN) of N functions on M time points
            %

            q1 = f_to_srvf(f, obj.warp_data.time);
            M = length(obj.warp_data.time);
            n = size(q1,2);
            mq = obj.warp_data.mqn;
            fn = zeros(M, n);
            qn = zeros(M, n);
            gam = zeros(M, n);
            for ii = 1:n
                gam(:, ii) = optimum_reparam(mq, q1(:, ii), obj.warp_data.time, ...
                    obj.warp_data.lambda, obj.warp_data.method);
                fn(:, ii) = warp_f_gamma(f(:, ii), gam(:, ii), obj.warp_data.time);
                qn(:, ii) = f_to_srvf(fn(:, ii), obj.warp_data.time);
            end


            if obj.srvf
                m_new = sign(fn(obj.id, :)) .* sqrt(abs(fn(obj.id, :)));
                qn1a = [qn; m_new];
            else
                qn1a = fn;
            end

            veca = zeros(M, n);
            psi = zeros(M, n);
            time = linspace(0,1,M);
            binsize = mean(diff(time));
            for i = 1:n
                if obj.log_der
                    out = gam_to_h(gam(:,i));
                else
                    psi(:, i) = sqrt(max(gradient(gam(:, i), binsize),0));
                    [out, ~] = inv_exp_map(obj.mu_psi, psi(:,i));
                end
                veca(:, i) = out;
            end

            c = (qn1a - obj.mqn)' * obj.U;
            cv = (obj.C*veca - obj.mv)' * obj.U1;

            Xi = [c cv];

            cz = Xi * obj.Uz;

            obj.new_coef = cz;
            obj.new_qn1 = qn1a;
            obj.new_h = veca;
        end
        
        function plot(obj)
            % plot plot elastic vertical fPCA results
            % -------------------------------------------------------------
            % Usage: obj.plot()
            cl = [
                "#66C2A5";
                "#FC8D62";
                "#8DA0CB";
                "#E78AC3";
                "#A6D854";
                "#FFD92F";
                "#E5C494";
                "#B3B3B3"
              ];
            idx = find(obj.stds == 0);
            [~, ~, p1] = size(obj.q_pca);
            time = obj.warp_data.time;
            ci = obj.stds;
            num_plot = ceil(p1/3);
            k = 1;
            for ii = 1:num_plot
                if (k > size(obj.q_pca,3))
                    break
                end
                figure;
                for k1 = 1:3
                    k = k1+(ii-1)*3;
                    subplot(2,3,k1);
                    if (k > size(obj.q_pca,3))
                        break
                    end
                    for i = 1:length(ci)
                        if i == idx
                            color = [0, 0, 0];
                        else
                            color = cl(i);
                        end
                        plot(time, obj.q_pca(:,i,k), 'Color', color, 'linewidth', 2); hold on;
                    end
                    title(['q domain: PD ' num2str(k)], 'fontsize', 14);
                    subplot(2,3,k1+3);
                    for i = 1:length(ci)
                        if i == idx
                            color = [0, 0, 0];
                        else
                            color = cl(i);
                        end
                        plot(time, obj.f_pca(:,i,k), 'Color', color, 'linewidth', 2); hold on;
                    end
                    title(['f domain: PD ' num2str(k)], 'fontsize', 14);
                end
            end
            cumm_coef = 100*cumsum(obj.latent)./sum(obj.latent);
            figure
            plot(cumm_coef, 'Color', cl(1));title('Coefficient Cumulative Percentage');ylabel('Percentage');xlabel('Index')
        end
    end
end

function [cz, Psi_q, Psi_h, sz, U, Uv, Uz] = jointfPCAd(qn, vec, C, var_exp)
% run univariate fpca
% q space
K = cov(qn.');

mqn = mean(qn, 2);

[U,S,~] = svd(K);

cumm_coef = cumsum(diag(S))/sum(diag(S));
no_q = find(cumm_coef >= var_exp, 1, 'first');
if isempty(no_q)
    no_q = 1;
end

c = (qn - mqn)' * U;
c = c(:, 1:no_q);
U = U(:, 1:no_q);

% warping functions
cvec = C*vec;
mh = mean(cvec, 2);
Kv = cov(cvec');

[Uv, Sv, ~] = svd(Kv);

cumm_coef = cumsum(diag(Sv)) / sum(diag(Sv));
no_v = find(cumm_coef >= var_exp, 1, 'first');
if isempty(no_v)
    no_v = 1;
end

cv = (cvec - mh)' * Uv;
cv = cv(:, 1:no_v);
Uv = Uv(:, 1:no_v);

% run multivariate fPCA
Xi = [c cv];
Z = 1./(size(Xi,1)-1) * (Xi' * Xi);

[Uz, Sz, ~] = svd(Z);
sz = diag(Sz);
cz = Xi * Uz;

Psi_q = U * Uz(1:no_q,:);
Psi_h = Uv * Uz((no_q+1):end, :);

end

function C = choose_C(qn, vec, time, id, mu_psi, srvf, log_der, var_exp)
% CHOOSE_C Weight of phase relative to amplitude
% The weight minimizes the error, in the original function space, of the
% reconstruction from a truncated joint basis. Without truncation the
% reconstruction does not depend on C.
mq = mean(qn, 2);
mv = mean(vec, 2);
qc = qn - mq;
vc = vec - mv;
var_q = sum(qc(:).^2);
var_v = sum(vc(:).^2);
if var_q == 0 || var_v <= eps*numel(vec)
    C = 1; % no amplitude or no phase variability
    return
end

% start from the weight giving amplitude and phase equal total variance
C0 = sqrt(var_q / var_v);
s2 = svd([qc; C0*vc], 'econ').^2;
no = find(cumsum(s2) >= var_exp*sum(s2), 1, 'first');
if isempty(no) || no >= size(qn,2) - 1
    % (nearly) untruncated, so the error would not identify C
    no = find(cumsum(s2) >= 0.99*sum(s2), 1, 'first');
end

f = joint_to_f(qn, vec, time, id, mu_psi, srvf, log_der);

% the error can have several local minima: scan, then refine the best
logC = log(C0) + linspace(-log(10), log(10), 9);
err = arrayfun(@trunc_err, logC);
[err_best, j] = min(err);
[x, err_x] = fminbnd(@trunc_err, logC(max(j-1,1)), logC(min(j+1,9)), ...
    optimset('TolX', 0.02, 'Display', 'off'));
if err_x > err_best
    x = logC(j);
end
C = exp(x);

    function err = trunc_err(logC)
        Cx = exp(logC);
        [U, S, V] = svd([qc; Cx*vc], 'econ');
        g = U(:,1:no) * S(1:no,1:no) * V(:,1:no)';
        M1 = size(qn, 1);
        fhat = joint_to_f(g(1:M1,:) + mq, g(M1+1:end,:)/Cx + mv, ...
            time, id, mu_psi, srvf, log_der);
        err = mean((fhat(:) - f(:)).^2);
    end
end

function f = joint_to_f(qn, vec, time, id, mu_psi, srvf, log_der)
% JOINT_TO_F Functions before alignment from their amplitude (qn) and phase
% (vec) representations, one function per column
time = time(:);
M = length(time);
if srvf
    fn = cumtrapz(time, qn(1:M,:).*abs(qn(1:M,:)));
    fn = fn - fn(id,:) + sign(qn(M+1,:)).*qn(M+1,:).^2;
else
    fn = qn;
end

f = zeros(M, size(qn,2));
t01 = (time - time(1)) / (time(end) - time(1));
for i = 1:size(qn,2)
    if log_der
        gam_dev = exp(vec(:,i) - max(vec(:,i)));
    else
        gam_dev = exp_map(mu_psi, vec(:,i)).^2;
    end
    % keep the warping function strictly increasing, so it can be inverted
    gam = cumtrapz(max(gam_dev, 1e-8*max(gam_dev)));
    % fn(t) = f(gam(t)), so f is fn interpolated from the points gam(t)
    f(:,i) = interp1(gam/gam(end), fn(:,i), t01);
end
end
