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
function [ CombinePara OccluPointDepth] = SolveOccluPoint(TriPoints, Ray)

% a*X_1 + b*X_2 + C*X_3 = alpha*Ray
% st. a+b+c = 1;
% solve a b c and alpha
% OccluPointDepth = alpha
% CombinePara = [a; b; c]

% Analytical Moller-Trumbore ray-triangle intersection (ray origin [0;0;0]):
% Solve a*P1 + b*P2 + c*P3 = alpha*Ray, a+b+c = 1
P1 = TriPoints(:, 1);
e1 = TriPoints(:, 2) - P1;
e2 = TriPoints(:, 3) - P1;
rx = Ray(1); ry = Ray(2); rz = Ray(3);
hx = ry*e2(3) - rz*e2(2);
hy = rz*e2(1) - rx*e2(3);
hz = rx*e2(2) - ry*e2(1);
detv = e1(1)*hx + e1(2)*hy + e1(3)*hz;
if abs(detv) < 1e-12
	CombinePara = [-Inf; -Inf; -Inf];
	OccluPointDepth = 0;
	return;
end
invDet = 1.0 / detv;
qx = -P1(2)*e1(3) + P1(3)*e1(2);
qy = -P1(3)*e1(1) + P1(1)*e1(3);
qz = -P1(1)*e1(2) + P1(2)*e1(1);
b = -(P1(1)*hx + P1(2)*hy + P1(3)*hz) * invDet;
c = (rx*qx + ry*qy + rz*qz) * invDet;
a = 1.0 - b - c;
CombinePara = [a; b; c];
OccluPointDepth = (e2(1)*qx + e2(2)*qy + e2(3)*qz) * invDet;

return;
