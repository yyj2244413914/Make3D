% *  This code was used in the following articles:
% *  [1] Learning 3-D Scene Structure from a Single Still Image, 
% *      Ashutosh Saxena, Min Sun, Andrew Y. Ng, 
% *      In ICCV workshop on 3D Representation for Recognition (3dRR-07), 2007.
% *      (best paper)
% *  [2] 3-D Reconstruction from Sparse Views using Monocular Vision, 
% *      Ashutosh Saxena, Min Sun, Andrew Y. Ng, 
% *      In ICCV workshop on Virtual Representations and Modeling 
% *      of Large-scale environments (VRML), 2007. 
% *  [3] 3-D Depth Reconstruction from a Single Still Image, 
% *      Ashutosh Saxena, Sung H. Chung, Andrew Y. Ng. 
% *      International Journal of Computer Vision (IJCV), Aug 2007. 
% *  [6] Learning Depth from Single Monocular Images, 
% *      Ashutosh Saxena, Sung H. Chung, Andrew Y. Ng. 
% *      In Neural Information Processing Systems (NIPS) 18, 2005.
% *
% *  These articles are available at:
% *  http://make3d.stanford.edu/publications
% * 
% *  We request that you cite the papers [1], [3] and [6] in any of
% *  your reports that uses this code. 
% *  Further, if you use the code in image3dstiching/ (multiple image version),
% *  then please cite [2].
% *  
% *  If you use the code in third_party/, then PLEASE CITE and follow the
% *  LICENSE OF THE CORRESPONDING THIRD PARTY CODE.
% *
% *  Finally, this code is for non-commercial use only.  For further 
% *  information and to obtain a copy of the license, see 
% *
% *  http://make3d.stanford.edu/publications/code
% *
% *  Also, the software distributed under the License is distributed on an 
% * "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either 
% *  express or implied.   See the License for the specific language governing 
% *  permissions and limitations under the License.
% *
% */
function [w, alfa, status, history, T_nt_hist] = ...
          SigmoidLogBarrierSolver( Para, t_0, alpha_0, w_0, method, ptol, pmaxi, VERBOSE)
% All arguments are optional.  You just need A, b (and S, q for inequality) (see INPUT below)
%
% l1 penalty approximate Problem with inequality constrain Solver
%
% exact problems form:
%
% minimize norm( Aw - b, 1) st, Sw+q<=0
%
% sigmoid approximate form:
%
% minimize sum_i (1/alfa)*( log( 1+exp(-alfa*( A(i,:)*w - b(i)))) + ...
%                      log( 1+exp(alfa*( A(i,:)*w - b(i))))  )
%           st, Sw+q <= 0 (log barrier approximation)
% 
% where variable is w and problem data are A, b, S, and q.
%
% INPUT
%
%  A       : mxn matrix;
%  b       : m vector; 
%  S       : lxn matrix;
%  q       : l vector;
%
%  method  : string; search direction method type
%               'cg'   : conjugate gradients method, 'pcg'
%               'pcg'  : preconditioned conjugate gradients method
%               'exact': exact method (default value)
%  ptol    : scalar; pcg relative tolerance. if empty, use adaptive rule.
%  pmaxi   : scalar: pcg maximum iteration. if empty, use default value (500).a
%  mu      : approximate_closeness factor; bigger -> more accurate
%  VERBOSE : enable disp  
%
% OUTPUT
%
%  w       : n vector; classifier
%  status  : scalar; +1: success, -1: maxiter exceeded
%  history :
%            row 1) phi (objective value)
%            row 2) norm(gradient of phi)
%            row 3) cumulative cg iterations
%
% USAGE EXAMPLE
%
%  [w,status] = (A, b, S, q, 'pcg');
%

% Author: Ashutosh Saxena <asaxena@cs.stanford.edu>
% Modified by Min Sun <aliensun@stanford.edu>

%DEBUG_FLAG = false;

global A b S inq

q = inq;

% FEASIBLAE DATA CHECK
[m,n]   = size(A);          % problem size: m examples, n features
[l,n_S]   = size(S);

if ~isempty(S)
 if n_S ~= n; disp('size inconsistance'); return; end  % stop if matrix dimension mismatch
end

%------------------------------------------------------------
%       INITIALIZE
%------------------------------------------------------------

% LOG BARRIER METHOD
EPSILON_GAP = 5e-5;
MU_t = 3;%15;	%4;   % for t -- log barrier.  Changed ASH
if(isempty(t_0)) t_0 = 500; end%500; end
t = t_0;

% SIGMOID APPROXIMATION
NUMERICAL_LIMIT_EXP = 3e2;      % this value is calculated such that exp(2*NUMERICAL_LIMIT_EXP) < inf
MU_alpha = 1;  ;%1.1;  %1.5;   % for sigmoidal
MU_alpha2 = 2;  %5;%1.5;  %1.5;   % for sigmoidal
ALPHA_MAX = 3000;
if(isempty(alpha_0 )) alpha_0 = 1e-1; end	% ERROR, actually, it should  be related to min(A*x-b) is set later in the code. See below
ALPHA_MIN = 500.0;		% should be atleast 100 -- ERROR

% NEWTON PARAMETERS
MAX_TNT_ITER    = 50;   %100;  %25;      % maximum Newton iteration
%ABSTOL          = 1e-8;     % terminates when the norm of gradient < ABSTOL
EPSILON         = 1e-6;  %1e-6;     % terminate when lambdasqr_by_2 < EPSILON

% LINE SEARCH PARAMETERS
ALPHA_LineSearch= 0.01;     % minimum fraction of decrease in norm(gradient)
BETA            = 0.5;      % stepsize decrease factor
MAX_LS_ITER     = 25;      % maximum backtracking line search iteration
%MIN_STEP_SIZE   = 1e-20;
s0 = 1;



% VARIABLE INITIALZE
% find a feasible set for Sw+q <= 0
if isempty(Para.ptry) Para.ptry = 2:3:n; end % might not be true
if isempty(Para.ptrz) Para.ptrz= 3:3:n; end% might not be true
if isempty(Para.Dist_Start) Para.Dist_Start = (n/3+1); end
if isempty(w_0)
    w = zeros( n,1);
    w(Para.ptry) = -0.1;
    w(Para.ptrz) = 1;
    ll = S*w;
    if Para.Dist_Start <= length(ll) && max(ll( Para.Dist_Start:end)) > 0
        factor = max(ll( Para.Dist_Start:end));
        factor = 0.9/factor;
        w = w*factor;
    end
else
    w = w_0(:);
end
q_tilde = q + 1e-15;

% setting starting alpha_0
alpha_0 = 1 / max( max(abs(A*w-b)), 1e-6 );
alfa = alpha_0;
alfa_max = alfa;

if ~isempty(S) && max( S*w+q_tilde) >= 0
    % Find strictly feasible starting w using MATLAB linprog (no YALMIP/SeDuMi required)
    [l_s, ~] = size(S);
    f_lp = [zeros(n, 1); -1];
    A_lp = [S, ones(l_s, 1)];
    b_lp = -q;
    lb_lp = [-10 * ones(n, 1); 0];
    ub_lp = [10 * ones(n, 1); 1.0];
    lp_opts = optimoptions('linprog', 'Display', 'off');
    [sol_lp, ~, exitflag_lp] = linprog(f_lp, A_lp, b_lp, [], [], lb_lp, ub_lp, lp_opts);
    if exitflag_lp > 0 && sol_lp(end) > 1e-9
        w = sol_lp(1:n);
    else
        w = S \ (-q - (1/Para.ClosestDist - 1/Para.FarestDist)/4 * ones(size(q)));
    end
    alpha_0 = 1 / max( max(abs(A*w-b)), 1e-6 );
    alfa = alpha_0;
    alfa_max = alfa;
end

% -----------------------------------------------------------
% META LOOP FOR CHANGING t and ALPHA
% ----------------------------------------------------------
history=[];
T_nt_hist=[];
	
if VERBOSE
	disp(sprintf('%15s %15s %11s %12s %10s %10s %7s %15s %15s',...
    			'exact obj', 'primal obj', 'alpha', 'MlogExpTerm',...
		      'norm(g)', 'lambda^2By2', ... 
		'gap', 'search_step', 'newton_steps'));
			%'normg_sigmoid', 'normg_t', ...
end

status = -1;
best_w = w;
outer_iter = 0;
MAX_OUTER_ITER = 30;
prevWarnState = warning('off', 'MATLAB:nearlySingularMatrix');
prevWarnState2 = warning('off', 'MATLAB:singularMatrix');
while (status ~= 2) && (outer_iter < MAX_OUTER_ITER)
   outer_iter = outer_iter + 1;

   history_Inner = [];

   dw =  zeros(n,1); % dw newton step

   total_linesearch = 0;
   ntiter = 0;
   %initialize Newton step
        logExpTerm = alfa*(A*w-b)';
        expTerm = exp(min(logExpTerm, NUMERICAL_LIMIT_EXP));
        expTerm_Rec = 1./(1+expTerm);
        inequalityTerm = min((S*w+q)', -1e-15);

        expTermNeg_Rec = 1./(1+exp(min(-logExpTerm, NUMERICAL_LIMIT_EXP)));
        g_sigmoid = (expTermNeg_Rec - expTerm_Rec) * t;
        gradphi_sigmoid = (g_sigmoid*A)';
        g_t = (-1./inequalityTerm);
        gradphi_t = (g_t*S)';
        gradphi = (gradphi_sigmoid + gradphi_t);
   
    newtonLoop = (ntiter <= MAX_TNT_ITER) && all(isfinite(gradphi));
 	while newtonLoop
        ntiter = ntiter + 1;

        indicesInf_Pos = find(logExpTerm > NUMERICAL_LIMIT_EXP);
        indicesInf_Neg = find(logExpTerm < -NUMERICAL_LIMIT_EXP);
    
        h_sigmoid = t * expTerm .* (expTerm_Rec.^2);
        h_sigmoid([indicesInf_Pos indicesInf_Neg]) = 0;
         
        %------------------------------------------------------------
        %       CALCULATE NEWTON STEP
        %------------------------------------------------------------
         
        hessphi_sigmoid =  (sparse(1:m,1:m,h_sigmoid)*A)' * A;
        h_t = g_t.^2;
        hessphi_t = ( (sparse(1:length(h_t), 1:length(h_t), h_t) * S )' * S ) / (2*alfa);
        hessphi = hessphi_sigmoid + hessphi_t;

        % Regularize Hessian if nearly singular (e.g. saturated sigmoids)
        regScale = 1e-8;
        dw = - hessphi \ gradphi;
        while (any(~isfinite(dw)) || -(gradphi' * dw) < 0) && regScale <= 1e2
            dw = - (hessphi + regScale * speye(n)) \ gradphi;
            regScale = regScale * 100;
        end
        if any(~isfinite(dw))
            break;
        end
        dw = dw / (2*alfa);
       
       % newton decrement===========================================
       lambdasqr = full(-( gradphi'*dw) );
       if ~isfinite(lambdasqr) || lambdasqr <= 0
           break;
       end
       
       %------------------------------------------------------------
       %   BACKTRACKING LINE SEARCH
       %------------------------------------------------------------
       s = s0;

       while any( (S*(w+s*dw)+q_tilde) >= 0 ) && (s > 1e-12)
           s = BETA*s;
       end
       if s <= 1e-12
           break;
       end

       normg = norm(gradphi);
       lsiter = 0;
       backIterationLoop = true;
       new_w = w;
       while backIterationLoop
           lsiter = lsiter+1;
           new_w = w+s*dw;
           logExpTerm = alfa*(A*new_w-b)';
           expTerm = exp(min(logExpTerm, NUMERICAL_LIMIT_EXP));
       
           inequalityTerm = (S*new_w+q)';
           if any(~isfinite(inequalityTerm)) || any(inequalityTerm >= 0)
               s = BETA*s;
               backIterationLoop = (lsiter <= MAX_LS_ITER) && (s > 1e-12);
               continue;
           end
                     
            expTerm_Rec = 1./(1+expTerm);
            expTermNeg_Rec = 1./(1+exp(min(-logExpTerm, NUMERICAL_LIMIT_EXP)));
            g_sigmoid = (expTermNeg_Rec - expTerm_Rec) * t;
            gradphi_sigmoid = (g_sigmoid*A)';
            g_t = (-1./inequalityTerm);
            gradphi_t = (g_t*S)';
            gradphi = (gradphi_sigmoid + gradphi_t);
            if any(~isfinite(gradphi))
                s = BETA*s;
                backIterationLoop = (lsiter <= MAX_LS_ITER) && (s > 1e-12);
                continue;
            end
           
            backIterationLoop = (lsiter <= MAX_LS_ITER) && ( norm(gradphi) > (1-ALPHA_LineSearch*s)*normg);
            s = BETA*s;
        end

        total_linesearch = total_linesearch + lsiter;

       if (lambdasqr/2 <= EPSILON)
            status = 1;
       end

       if all(isfinite(new_w)) && (isempty(S) || max(S*new_w + q_tilde) < 0)
           w = new_w;
           best_w = w;
       else
           break;
       end

       newtonLoop = (ntiter <= MAX_TNT_ITER) && (lambdasqr/2 > EPSILON) && (lsiter < MAX_LS_ITER);
    end % -----------END of the MAIN LOOP-----------------------------

   % Tighten the sigmoid and log approximation

    
   gap = m/t;
	if VERBOSE
       		Exact_phi_sigmoid = norm( logExpTerm/alfa, 1); % only for debug

		normg_sigmoid = norm(gradphi_sigmoid);
		normg_t = norm(gradphi_t);
       		normdw = norm( dw);
       		normg = norm( gradphi);
            expTermNeg = exp(-logExpTerm);
             phi_sigmoid = ( log( 1+ expTermNeg ) + log( 1+ expTerm) );
        phi_sigmoid( indicesInf_Pos ) = logExpTerm( indicesInf_Pos ); 
        phi_sigmoid( indicesInf_Neg ) = -logExpTerm( indicesInf_Neg ); 
        phi_sigmoid = (1/alfa) * sum(phi_sigmoid,2);
 
        logBarrierValue = -sum(log( -inequalityTerm ) );
            
       		f_new = phi_sigmoid + logBarrierValue / t;	% MIN -- fixed ? 
            Exact_f = Exact_phi_sigmoid + logBarrierValue / t;	% MIN -- fixed
          disp(sprintf('%15.6e %15.6e %4.5e %10.2e %10.2e %10.2e %10.2d %10d %10d',...
                Exact_f, f_new, alfa, max(abs( logExpTerm)), normg, lambdasqr/2, ...
				gap, total_linesearch, ntiter));
				%	normg_sigmoid, normg_t, ...
	end

   T_nt_hist = [T_nt_hist history_Inner];
   history=[history [length(history_Inner); gap]];
   
	%if alfa >= ALPHA_MIN/MU_alpha
	epsilon_gap = EPSILON_GAP;
	%else
	%	epsilon_gap = (1-alfa/ALPHA_MIN)*1e2 + (alfa/ALPHA_MIN)*EPSILON_GAP; 
    %end

    if (alfa > ALPHA_MIN) && (gap < epsilon_gap) && (status >= 1)
       	%disp('Alpha and Gap reached');
        status=2;
    end
%   alfa = min(alfa*MU_alpha, ALPHA_MAX);
%    alfa_max = min(alfa_max*MU_alpha2, ALPHA_MAX);
%    if (alfa > ALPHA_MIN) && (status >= 1)
%        t = MU_t*t;         % if just waiting for gap, then increase it at double speed
%    end

    t = MU_t*t;
    alfa = min(alfa*MU_alpha2, ALPHA_MAX);
    alfa_max = min(alfa*MU_alpha2, ALPHA_MAX);
    
end

warning(prevWarnState);
warning(prevWarnState2);
w = best_w;
if status < 1
    status = 1;
end

return;

