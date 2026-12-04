%% ========================================================================
%  NUMERICAL ANALYSIS SOLVER — Root-Finding Methods
%  Methods: Newton | Secant | Bisection | Fixed-Point | False-Position
%  Features: Full iteration tables, convergence/divergence detection, plots
%% ========================================================================

function NumericalSolver()
    clc; clear; close all;

    fprintf('\n');
    fprintf('╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║          NUMERICAL ANALYSIS — ROOT FINDING SOLVER           ║\n');
    fprintf('║   Newton | Secant | Bisection | Fixed-Point | False-Pos     ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n\n');

    %% ── EQUATION INPUT ────────────────────────────────────────────────────
    fprintf('Enter your equation in terms of x.\n');
    fprintf('Examples:  x^3 - x - 2\n');
    fprintf('           cos(x) - x\n');
    fprintf('           exp(x) - 3*x\n');
    fprintf('           x^2 - 4\n\n');

    eq_str = input('  f(x) = ', 's');
    f = str2func(['@(x) ' eq_str]);

    % Validate function
    try
        test_val = f(1);
        if ~isnumeric(test_val) || ~isscalar(test_val)
            error('Invalid');
        end
    catch
        fprintf('\n[ERROR] Could not parse the equation. Please check syntax.\n');
        return;
    end

    %% ── TOLERANCE & MAX ITERATIONS ────────────────────────────────────────
    fprintf('\n── Solver Settings ─────────────────────────────────────────────\n');
    tol_in = input('  Tolerance (default 1e-6): ', 's');
    if isempty(tol_in), tol = 1e-6; else, tol = str2double(tol_in); end

    iter_in = input('  Max iterations (default 100): ', 's');
    if isempty(iter_in), maxIter = 100; else, maxIter = str2num(iter_in); end %#ok<ST2NM>

    fprintf('\n── Choose a Method ─────────────────────────────────────────────\n');
    fprintf('  [1] Newton''s Method\n');
    fprintf('  [2] Secant Method\n');
    fprintf('  [3] Bisection Method\n');
    fprintf('  [4] Fixed-Point Iteration\n');
    fprintf('  [5] False-Position Method (Regula Falsi)\n');
    fprintf('  [6] Run ALL Methods\n\n');

    method_in = input('  Your choice: ', 's');
    method_choice = str2double(method_in);

    if isnan(method_choice) || ~ismember(method_choice, 1:6)
        fprintf('[ERROR] Invalid choice.\n'); return;
    end

    %% ── DISPATCH ──────────────────────────────────────────────────────────
    switch method_choice
        case 1, run_newton(f, eq_str, tol, maxIter);
        case 2, run_secant(f, eq_str, tol, maxIter);
        case 3, run_bisection(f, eq_str, tol, maxIter);
        case 4, run_fixedpoint(f, eq_str, tol, maxIter);
        case 5, run_falseposition(f, eq_str, tol, maxIter);
        case 6, run_all(f, eq_str, tol, maxIter);
    end
end

%% ════════════════════════════════════════════════════════════════════════
%  1 ── NEWTON'S METHOD
%% ════════════════════════════════════════════════════════════════════════
function run_newton(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                    NEWTON''S METHOD                          ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n');
    fprintf('  Formula: x_{n+1} = x_n - f(x_n)/f''(x_n)\n\n');

    x0_in = input('  Initial guess x0: ', 's');
    x0 = str2double(x0_in);

    h = 1e-7;   % step for numerical derivative
    df = @(x) (f(x+h) - f(x-h)) / (2*h);

    fprintf('\n%-6s %-18s %-18s %-18s %-18s\n', ...
        'Iter', 'x_n', 'f(x_n)', 'f''(x_n)', '|Error|');
    fprintf('%s\n', repmat('─',1,82));

    x = x0;
    errors = zeros(maxIter,1);
    xs     = zeros(maxIter,1);
    converged = false;

    for n = 1:maxIter
        fx  = f(x);
        dfx = df(x);

        if abs(dfx) < 1e-12
            fprintf('\n[DIVERGENCE] Derivative ≈ 0 at x = %.6f. Method fails.\n', x);
            break;
        end

        x_new = x - fx/dfx;
        err   = abs(x_new - x);
        errors(n) = err;
        xs(n)     = x_new;

        fprintf('%-6d %-18.10f %-18.10f %-18.10f %-18.2e\n', n, x, fx, dfx, err);

        if err < tol
            fprintf('%s\n', repmat('─',1,82));
            fprintf('\n✔ CONVERGED at iteration %d\n', n);
            fprintf('  Root ≈ %.10f\n', x_new);
            fprintf('  f(root) = %.4e\n', f(x_new));
            converged = true;
            errors = errors(1:n);
            xs     = xs(1:n);
            break;
        end

        % Divergence check
        if n > 5 && err > errors(max(1,n-3))*10
            fprintf('\n✘ DIVERGING — error is growing. Stopping.\n');
            errors = errors(1:n); xs = xs(1:n);
            break;
        end

        x = x_new;
    end

    if ~converged && numel(errors(errors>0)) == maxIter
        fprintf('\n✘ Did NOT converge in %d iterations.\n', maxIter);
    end

    plot_convergence(errors(errors>0), xs(xs~=0), 'Newton''s Method', eq_str, tol);
end

%% ════════════════════════════════════════════════════════════════════════
%  2 ── SECANT METHOD
%% ════════════════════════════════════════════════════════════════════════
function run_secant(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                     SECANT METHOD                           ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n');
    fprintf('  Formula: x_{n+1} = x_n - f(x_n)*(x_n - x_{n-1})/(f(x_n)-f(x_{n-1}))\n\n');

    x0 = str2double(input('  First initial guess  x0: ', 's'));
    x1 = str2double(input('  Second initial guess x1: ', 's'));

    fprintf('\n%-6s %-18s %-18s %-18s\n', 'Iter','x_n','f(x_n)','|Error|');
    fprintf('%s\n', repmat('─',1,66));

    errors = zeros(maxIter,1);
    xs     = zeros(maxIter,1);
    converged = false;

    for n = 1:maxIter
        f0 = f(x0); f1 = f(x1);

        if abs(f1-f0) < 1e-12
            fprintf('\n[DIVERGENCE] f(x1)=f(x0) — division by zero. Method fails.\n');
            break;
        end

        x2  = x1 - f1*(x1-x0)/(f1-f0);
        err = abs(x2-x1);
        errors(n) = err; xs(n) = x2;

        fprintf('%-6d %-18.10f %-18.10f %-18.2e\n', n, x1, f1, err);

        if err < tol
            fprintf('%s\n', repmat('─',1,66));
            fprintf('\n✔ CONVERGED at iteration %d\n', n);
            fprintf('  Root ≈ %.10f\n', x2);
            fprintf('  f(root) = %.4e\n', f(x2));
            converged = true;
            errors = errors(1:n); xs = xs(1:n);
            break;
        end

        if n > 5 && err > errors(max(1,n-3))*10
            fprintf('\n✘ DIVERGING — error is growing. Stopping.\n');
            errors = errors(1:n); xs = xs(1:n); break;
        end

        x0 = x1; x1 = x2;
    end

    if ~converged && numel(errors(errors>0)) == maxIter
        fprintf('\n✘ Did NOT converge in %d iterations.\n', maxIter);
    end

    plot_convergence(errors(errors>0), xs(xs~=0), 'Secant Method', eq_str, tol);
end

%% ════════════════════════════════════════════════════════════════════════
%  3 ── BISECTION METHOD
%% ════════════════════════════════════════════════════════════════════════
function run_bisection(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                   BISECTION METHOD                          ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n');
    fprintf('  Formula: x_{mid} = (a+b)/2 ; bracket the sign change\n\n');

    a = str2double(input('  Left bracket  a: ', 's'));
    b = str2double(input('  Right bracket b: ', 's'));

    if f(a)*f(b) >= 0
        fprintf('\n[ERROR] f(a) and f(b) must have opposite signs.\n');
        fprintf('  f(%.4f) = %.4f,  f(%.4f) = %.4f\n', a,f(a),b,f(b));
        return;
    end

    fprintf('\n%-6s %-12s %-12s %-18s %-18s %-14s\n', ...
        'Iter','a','b','x_mid','f(x_mid)','|Error|');
    fprintf('%s\n', repmat('─',1,86));

    errors = zeros(maxIter,1);
    xs     = zeros(maxIter,1);
    converged = false;

    for n = 1:maxIter
        xm  = (a+b)/2;
        fxm = f(xm);
        err = (b-a)/2;
        errors(n) = err; xs(n) = xm;

        fprintf('%-6d %-12.6f %-12.6f %-18.10f %-18.10f %-14.2e\n', ...
            n, a, b, xm, fxm, err);

        if err < tol || abs(fxm) < tol
            fprintf('%s\n', repmat('─',1,86));
            fprintf('\n✔ CONVERGED at iteration %d\n', n);
            fprintf('  Root ≈ %.10f\n', xm);
            fprintf('  f(root) = %.4e\n', fxm);
            converged = true;
            errors = errors(1:n); xs = xs(1:n); break;
        end

        if f(a)*fxm < 0, b = xm; else, a = xm; end
    end

    if ~converged && numel(errors(errors>0)) == maxIter
        fprintf('\n✘ Did NOT converge in %d iterations.\n', maxIter);
    end

    plot_convergence(errors, xs(xs~=0), 'Bisection Method', eq_str, tol);
end

%% ════════════════════════════════════════════════════════════════════════
%  4 ── FIXED-POINT ITERATION
%% ════════════════════════════════════════════════════════════════════════
function run_fixedpoint(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                 FIXED-POINT ITERATION                       ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n');
    fprintf('  Rearrange f(x)=0 to x = g(x), then iterate x_{n+1} = g(x_n)\n');
    fprintf('  f(x) = %s\n\n', eq_str);
    fprintf('  Enter g(x) such that x = g(x) is equivalent to f(x) = 0.\n');
    fprintf('  Example: if f(x) = x^2 - 2, you could write g(x) = sqrt(2)\n\n');

    g_str = input('  g(x) = ', 's');
    g = str2func(['@(x) ' g_str]);

    x0 = str2double(input('  Initial guess x0: ', 's'));

    fprintf('\n%-6s %-18s %-18s %-18s\n','Iter','x_n','g(x_n)','|Error|');
    fprintf('%s\n', repmat('─',1,66));

    x = x0;
    errors = zeros(maxIter,1);
    xs     = zeros(maxIter,1);
    converged = false;

    for n = 1:maxIter
        try
            x_new = g(x);
        catch
            fprintf('\n[ERROR] g(x) undefined at x=%.6f\n', x); break;
        end

        err = abs(x_new - x);
        errors(n) = err; xs(n) = x_new;

        fprintf('%-6d %-18.10f %-18.10f %-18.2e\n', n, x, x_new, err);

        if err < tol
            fprintf('%s\n', repmat('─',1,66));
            fprintf('\n✔ CONVERGED at iteration %d\n', n);
            fprintf('  Root ≈ %.10f\n', x_new);
            fprintf('  f(root) = %.4e\n', f(x_new));
            converged = true;
            errors = errors(1:n); xs = xs(1:n); break;
        end

        if n > 5 && err > errors(max(1,n-3))*100
            fprintf('\n✘ DIVERGING — |g''(x)| > 1, iterations diverge. Stopping.\n');
            fprintf('  Try a different rearrangement g(x).\n');
            errors = errors(1:n); xs = xs(1:n); break;
        end

        if abs(x_new) > 1e10
            fprintf('\n✘ DIVERGING — solution blowing up.\n');
            errors = errors(1:n); xs = xs(1:n); break;
        end

        x = x_new;
    end

    if ~converged && numel(errors(errors>0)) == maxIter
        fprintf('\n✘ Did NOT converge in %d iterations.\n', maxIter);
    end

    plot_convergence(errors(errors>0), xs(xs~=0), 'Fixed-Point Iteration', eq_str, tol);
end

%% ════════════════════════════════════════════════════════════════════════
%  5 ── FALSE-POSITION METHOD (Regula Falsi)
%% ════════════════════════════════════════════════════════════════════════
function run_falseposition(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║             FALSE-POSITION METHOD (Regula Falsi)            ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n');
    fprintf('  Formula: x_r = b - f(b)*(a-b)/(f(a)-f(b))\n\n');

    a = str2double(input('  Left bracket  a: ', 's'));
    b = str2double(input('  Right bracket b: ', 's'));

    if f(a)*f(b) >= 0
        fprintf('\n[ERROR] f(a) and f(b) must have opposite signs.\n');
        fprintf('  f(%.4f) = %.4f,  f(%.4f) = %.4f\n', a,f(a),b,f(b));
        return;
    end

    fprintf('\n%-6s %-12s %-12s %-18s %-18s %-14s\n', ...
        'Iter','a','b','x_r','f(x_r)','|Error|');
    fprintf('%s\n', repmat('─',1,86));

    xr_old = a;
    errors = zeros(maxIter,1);
    xs     = zeros(maxIter,1);
    converged = false;

    for n = 1:maxIter
        fa = f(a); fb = f(b);

        if abs(fa - fb) < 1e-12
            fprintf('\n[DIVERGENCE] f(a)=f(b) — denominator zero.\n'); break;
        end

        xr  = b - fb*(a-b)/(fa-fb);
        fxr = f(xr);
        err = abs(xr - xr_old);
        errors(n) = err; xs(n) = xr;

        fprintf('%-6d %-12.6f %-12.6f %-18.10f %-18.10f %-14.2e\n', ...
            n, a, b, xr, fxr, err);

        if err < tol || abs(fxr) < tol
            fprintf('%s\n', repmat('─',1,86));
            fprintf('\n✔ CONVERGED at iteration %d\n', n);
            fprintf('  Root ≈ %.10f\n', xr);
            fprintf('  f(root) = %.4e\n', fxr);
            converged = true;
            errors = errors(1:n); xs = xs(1:n); break;
        end

        if fa*fxr < 0, b = xr; else, a = xr; end
        xr_old = xr;
    end

    if ~converged && numel(errors(errors>0)) == maxIter
        fprintf('\n✘ Did NOT converge in %d iterations.\n', maxIter);
    end

    plot_convergence(errors(errors>0), xs(xs~=0), 'False-Position Method', eq_str, tol);
end

%% ════════════════════════════════════════════════════════════════════════
%  6 ── RUN ALL METHODS (comparison mode)
%% ════════════════════════════════════════════════════════════════════════
function run_all(f, eq_str, tol, maxIter)
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                  RUN ALL METHODS — COMPARE                  ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n\n');

    fprintf('You need to supply initial guesses for ALL methods.\n');
    fprintf('For Newton & Secant & Fixed-Point, we need x0 (and x1).\n');
    fprintf('For Bisection & False-Position, we need bracketing [a, b].\n\n');

    x0 = str2double(input('  Initial guess x0              : ', 's'));
    x1 = str2double(input('  Second guess  x1 (Secant)    : ', 's'));
    a  = str2double(input('  Left bracket  a  (Bisection) : ', 's'));
    b  = str2double(input('  Right bracket b  (Bisection) : ', 's'));

    fprintf('\nFixed-Point needs g(x) where x=g(x) <=> f(x)=0\n');
    g_str = input('  g(x) = ', 's');
    g = str2func(['@(x) ' g_str]);

    h = 1e-7;
    df = @(x) (f(x+h) - f(x-h)) / (2*h);

    methods  = {'Newton','Secant','Bisection','Fixed-Point','False-Position'};
    iters_all = zeros(1,5);
    roots_all = zeros(1,5);
    conv_all  = false(1,5);

    all_errors = cell(1,5);

    %% ── Newton ──────────────────────────────────────────────────────────
    x = x0; errs = [];
    for n = 1:maxIter
        fx = f(x); dfx = df(x);
        if abs(dfx)<1e-12, break; end
        xn = x - fx/dfx; err = abs(xn-x); errs(end+1) = err; %#ok<AGROW>
        if err<tol, roots_all(1)=xn; iters_all(1)=n; conv_all(1)=true; break; end
        x = xn;
    end
    all_errors{1} = errs;

    %% ── Secant ──────────────────────────────────────────────────────────
    xa=x0; xb=x1; errs=[];
    for n=1:maxIter
        f0=f(xa); f1=f(xb);
        if abs(f1-f0)<1e-12, break; end
        xn=xb-f1*(xb-xa)/(f1-f0); err=abs(xn-xb); errs(end+1)=err; %#ok<AGROW>
        if err<tol, roots_all(2)=xn; iters_all(2)=n; conv_all(2)=true; break; end
        xa=xb; xb=xn;
    end
    all_errors{2} = errs;

    %% ── Bisection ───────────────────────────────────────────────────────
    aa=a; bb=b; errs=[];
    if f(a)*f(b)<0
        for n=1:maxIter
            xm=(aa+bb)/2; err=(bb-aa)/2; errs(end+1)=err; %#ok<AGROW>
            if err<tol||abs(f(xm))<tol
                roots_all(3)=xm; iters_all(3)=n; conv_all(3)=true; break; end
            if f(aa)*f(xm)<0, bb=xm; else, aa=xm; end
        end
    end
    all_errors{3} = errs;

    %% ── Fixed-Point ─────────────────────────────────────────────────────
    x=x0; errs=[];
    for n=1:maxIter
        try xn=g(x); catch, break; end
        err=abs(xn-x); errs(end+1)=err; %#ok<AGROW>
        if err<tol, roots_all(4)=xn; iters_all(4)=n; conv_all(4)=true; break; end
        if abs(xn)>1e10, break; end
        x=xn;
    end
    all_errors{4} = errs;

    %% ── False-Position ───────────────────────────────────────────────────
    aa=a; bb=b; xr_old=a; errs=[];
    if f(a)*f(b)<0
        for n=1:maxIter
            fa2=f(aa); fb2=f(bb);
            if abs(fa2-fb2)<1e-12, break; end
            xr=bb-fb2*(aa-bb)/(fa2-fb2); err=abs(xr-xr_old); errs(end+1)=err; %#ok<AGROW>
            if err<tol||abs(f(xr))<tol
                roots_all(5)=xr; iters_all(5)=n; conv_all(5)=true; break; end
            if fa2*f(xr)<0, bb=xr; else, aa=xr; end
            xr_old=xr;
        end
    end
    all_errors{5} = errs;

    %% ── Summary Table ────────────────────────────────────────────────────
    fprintf('\n\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║                   COMPARISON SUMMARY                        ║\n');
    fprintf('╚══════════════════════════════════════════════════════════════╝\n\n');
    fprintf('%-22s %-12s %-16s %-12s\n','Method','Converged','Root','Iterations');
    fprintf('%s\n', repmat('─',1,68));
    for k=1:5
        if conv_all(k)
            status = '✔ YES';
            root_s = sprintf('%.8f', roots_all(k));
            iter_s = sprintf('%d', iters_all(k));
        else
            status = '✘ NO';
            root_s = 'N/A';
            iter_s = 'N/A';
        end
        fprintf('%-22s %-12s %-16s %-12s\n', methods{k}, status, root_s, iter_s);
    end

    %% ── Comparison Plot ─────────────────────────────────────────────────
    figure('Name','All Methods — Convergence Comparison','Color','w','Position',[100 100 1100 650]);
    colors = {'#E63946','#2A9D8F','#E9C46A','#A8DADC','#F4A261'};

    subplot(1,2,1); hold on; grid on;
    title(sprintf('Convergence: f(x) = %s', eq_str),'FontSize',13,'FontWeight','bold');
    xlabel('Iteration','FontSize',11); ylabel('|Error|','FontSize',11);
    set(gca,'YScale','log','FontSize',10);
    yline(tol,'k--','LineWidth',1.5,'Label','Tolerance');
    legends = {};
    for k=1:5
        if ~isempty(all_errors{k})
            e = all_errors{k};
            plot(1:numel(e), e, '-o','Color',colors{k},'LineWidth',2,...
                'MarkerSize',5,'MarkerFaceColor',colors{k});
            legends{end+1} = methods{k}; %#ok<AGROW>
        end
    end
    legend(legends,'Location','northeast','FontSize',9);

    subplot(1,2,2); hold on; grid on;
    title('Iterations to Converge','FontSize',13,'FontWeight','bold');
    xlabel('Method','FontSize',11); ylabel('Iterations','FontSize',11);
    bar_vals = iters_all; bar_vals(~conv_all) = 0;
    b = bar(bar_vals, 0.6);
    b.FaceColor = 'flat';
    for k=1:5
        b.CData(k,:) = hex2rgb(colors{k});
        if conv_all(k)
            text(k, bar_vals(k)+0.3, sprintf('%d', iters_all(k)), ...
                'HorizontalAlignment','center','FontWeight','bold','FontSize',10);
        else
            text(k, 1, '✘', 'HorizontalAlignment','center','FontSize',14,'Color','r');
        end
    end
    xticks(1:5); xticklabels(methods); xtickangle(20);
    set(gca,'FontSize',9);

    sgtitle(sprintf('Numerical Root-Finding Comparison | f(x) = %s | tol = %.0e', eq_str, tol),...
        'FontSize',14,'FontWeight','bold');
end

%% ════════════════════════════════════════════════════════════════════════
%  HELPER — CONVERGENCE PLOT
%% ════════════════════════════════════════════════════════════════════════
function plot_convergence(errors, xs, method_name, eq_str, tol)
    if isempty(errors), return; end

    figure('Name',['Convergence — ' method_name],'Color','w','Position',[150 150 1050 500]);

    %% Left: error vs iteration (log scale)
    subplot(1,3,1); hold on; grid on; box on;
    iters = 1:numel(errors);
    plot(iters, errors, '-o','Color','#E63946','LineWidth',2,...
        'MarkerSize',6,'MarkerFaceColor','#E63946');
    yline(tol,'k--','LineWidth',1.5,'Label',sprintf('tol=%.0e',tol));
    set(gca,'YScale','log','FontSize',10);
    xlabel('Iteration','FontSize',11); ylabel('|Error|','FontSize',11);
    title('Error Convergence (log)','FontSize',12,'FontWeight','bold');

    % Mark convergence
    if errors(end) < tol
        plot(iters(end), errors(end),'g^','MarkerSize',12,'MarkerFaceColor','g');
        text(iters(end), errors(end)*2, ' Converged','Color','g','FontWeight','bold');
    else
        text(0.5, 0.9,'DIVERGED','Units','normalized','Color','r',...
            'FontWeight','bold','FontSize',14,'HorizontalAlignment','center');
    end

    %% Middle: root estimates vs iteration
    subplot(1,3,2); hold on; grid on; box on;
    plot(1:numel(xs), xs, '-s','Color','#2A9D8F','LineWidth',2,...
        'MarkerSize',6,'MarkerFaceColor','#2A9D8F');
    if errors(end) < tol
        yline(xs(end),'k--','LineWidth',1.5,'Label',sprintf('root≈%.6f',xs(end)));
    end
    xlabel('Iteration','FontSize',11); ylabel('x_n (estimate)','FontSize',11);
    title('Root Estimate Progress','FontSize',12,'FontWeight','bold');
    set(gca,'FontSize',10);

    %% Right: function plot with root
    subplot(1,3,3); hold on; grid on; box on;
    root_est = xs(end);
    span = max(abs(xs))*1.5 + 2;
    xv = linspace(root_est - span, root_est + span, 600);

    try
        f_temp = str2func(['@(x) ' eq_str]);
        yv = arrayfun(f_temp, xv);
        yv(abs(yv)>100) = NaN;
        plot(xv, yv, 'Color','#264653','LineWidth',2.5);
        yline(0,'k-','LineWidth',1);
        if errors(end) < tol
            plot(root_est, f_temp(root_est), 'r*','MarkerSize',14,...
                'LineWidth',2,'DisplayName',sprintf('Root≈%.4f',root_est));
        end
    catch
    end

    xlabel('x','FontSize',11); ylabel('f(x)','FontSize',11);
    title(sprintf('f(x) = %s',eq_str),'FontSize',12,'FontWeight','bold','Interpreter','none');
    legend('f(x)','','Root','Location','best','FontSize',9);
    set(gca,'FontSize',10);

    sgtitle(sprintf('%s  |  Convergence Analysis  |  tol = %.0e', method_name, tol),...
        'FontSize',14,'FontWeight','bold');
end

%% ════════════════════════════════════════════════════════════════════════
%  UTILITY — hex color to rgb
%% ════════════════════════════════════════════════════════════════════════
function rgb = hex2rgb(hex)
    hex = strrep(hex,'#','');
    rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end