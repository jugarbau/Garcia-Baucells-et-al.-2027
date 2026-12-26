classdef RawDataHandler_HDF5 < handle
    %UNTITLED Summary of this class goes here
    %   Detailed explanation goes here
   
    properties (Access = private)
        fileID;
        filename;
        
        N_rawdata;
        N_reference;
    end
    
    methods
        function [obj, N_rawdata, N_reference] = RawDataHandler_HDF5(HDF5file)
            files = dir('*.hdf5');
              found = false;
            for i = 1:length(files)
                if contains(files(i).name, 'BrillouinRawdata')
                    HDF5file = files(i).name;
                    found = true;
                    break;
                end
            end
            if ~found
                error('File containing BrillouinRawdata not found');
            end
            obj.filename = HDF5file; % exact file name
            obj.fileID = H5F.open(HDF5file);
            
            N_rawdata = length(HDF5_GetListOfDatasets(obj.fileID, 'sample'));
            obj.N_rawdata = N_rawdata;
            
            N_reference = length(HDF5_GetListOfDatasets(obj.fileID, 'reference'));
            obj.N_reference = N_reference;
        end
        
        function filename = getFilename(obj)
            tmp = strsplit(obj.filename, '_');
            filename = strjoin(tmp(1:end-1),'');
        end
        
        function img = readReferenceImage(obj,index)
            if index<1 || index>obj.N_reference
                error("Index not valid");
            end
            img = double(h5read(obj.filename, strcat('/reference/',num2str(index-1))));
        end
        function img = readRawImage(obj,index)            
            if index<1 || index>obj.N_rawdata
                error("Index not valid");
            end
            img = double(h5read(obj.filename, strcat('/sample/',num2str(index-1))));
        end
        function [x, y, z, nX, nY, nZ] = getXYZ(obj)            
            tmp = h5read(obj.filename, '/analysed data');
            tmp = tmp.StagePosition0x28um0x29;
            x=tmp.x;y=tmp.y;z=tmp.z;
            
            nX = numel(unique(x)); dX = max(x)/(nX-1);
            nY = numel(unique(y)); dY = max(y)/(nY-1);
            nZ = numel(unique(z)); dZ = max(z)/(nZ-1);
        end
        
        function [col] = get_column_from_analysed_data(obj, col_name)            
            tmp = h5read(obj.filename, '/analysed data');
            col = tmp.(RawDataHandler_HDF5.get_column_name(col_name));
        end
        
        function [data] = get_typical_data(obj)            
            data.shift = obj.get_column_from_analysed_data('shift(GHz)');
            data.width = obj.get_column_from_analysed_data('width(GHz)');
            data.R2 = obj.get_column_from_analysed_data('goodnessOfFit').R0x2Dsquare;
        end
        
        function [N_ref] = getN_reference(obj) 
            N_ref=obj.N_reference;
        end
        function [N_raw] = getN_raw(obj) 
            N_raw=obj.N_rawdata;
        end
        
        function delete(obj)
            H5F.close(obj.fileID);
        end        
 
    end
    
    methods (Static)
        function col_name = get_column_name(name)
            keySet = {'point#','timestamp','background','Peak1Pos','Peak2Pos','width(px)','Peak1A','Peak2Pos','goodnessOfFit','shift(GHz)','width(GHz)','calibration#','MHzPerPixel','LaserIntensity(mW)'};
            valueSet = {'point0x23','timestamp','background','Peak1Pos','Peak2Pos','width0x28px0x29','Peak1A','Peak2Pos','goodnessOfFit','shift0x28GHz0x29','width0x28GHz0x29','calibration0x23','MHzPerPixel','LaserIntensity0x28mW0x29'};
            
            M = containers.Map(keySet, valueSet);
            col_name = M(name);
        end
    end
    
    methods (Access = private)
        
    end
end
