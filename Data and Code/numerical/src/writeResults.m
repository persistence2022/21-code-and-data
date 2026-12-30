function writeResults(folder,name,headers,X)
assert(size(X,2)==numel(headers))
file = fullfile(folder,name+".csv");
fh = fopen(file,'w','n','UTF-8');
assert(fh>0)
cleanup = onCleanup(@() fclose(fh));
fprintf(fh,'%s\n',strjoin(headers,','));
fprintf(fh,[repmat('%.17g,',1,size(X,2)-1) '%.17g\n'],X.');
end
