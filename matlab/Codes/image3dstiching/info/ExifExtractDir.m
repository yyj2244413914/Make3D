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
function [ImgInfo]=ExifExtractDir(Fdir,ImgInfo)

% This function extract the Exif info from every image in Fdir
if ~isfolder(fullfile(Fdir, 'Wrl')), mkdir(fullfile(Fdir, 'Wrl')); end
if ~isfolder(fullfile(Fdir, 'data')), mkdir(fullfile(Fdir, 'data')); end
if ~isfolder(fullfile(Fdir, 'ModelStatus')), mkdir(fullfile(Fdir, 'ModelStatus')); end
FileList = dir(fullfile(Fdir, 'jpg'));
count = 1;
for i = 1:length( FileList)
	if ~FileList(i).isdir && ~isempty(regexpi(FileList(i).name, '\.(jpg|jpeg)$'))
        imgFile = fullfile(Fdir, 'jpg', FileList(i).name);
        TempExifInfo = exifread(imgFile);
        TempExifInfo.name = FileList(i).name;
    	TempExifInfo.IDName = regexprep(FileList(i).name, '\.(jpg|jpeg|JPG|JPEG)$', '');
	    ImgInfo( count).ExifInfo = TempExifInfo;	
        count = count + 1;
	    if ~isfolder(fullfile(Fdir, 'Wrl', TempExifInfo.IDName)), mkdir(fullfile(Fdir, 'Wrl', TempExifInfo.IDName)); end
    	if ~isfolder(fullfile(Fdir, 'data', TempExifInfo.IDName)), mkdir(fullfile(Fdir, 'data', TempExifInfo.IDName)); end
        copyfile(imgFile, fullfile(Fdir, 'Wrl', TempExifInfo.IDName, [TempExifInfo.IDName '.jpg']));
        copyfile(imgFile, fullfile(Fdir, 'Wrl', [TempExifInfo.IDName '.jpg']));
	end
end

return;
