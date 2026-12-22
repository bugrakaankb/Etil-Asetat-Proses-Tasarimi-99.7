function td_yaz(dosya, ad, D, metin, metinAd)
% TD_YAZ  Tabloyu CSV olarak yazar (MATLAB ve Octave'da calisir).
% metin: istege bagli metin sutunu (hucre dizisi), metinAd: sutun adi
fid = fopen(dosya, 'w');
if nargin > 3, fprintf(fid, '%s;', metinAd); end
fprintf(fid, '%s;', ad{1:end-1}); fprintf(fid, '%s\n', ad{end});
for k = 1:size(D,1)
    if nargin > 3, fprintf(fid, '%s;', metin{k}); end
    fprintf(fid, '%.10g;', D(k,1:end-1)); fprintf(fid, '%.10g\n', D(k,end));
end
fclose(fid);
end
