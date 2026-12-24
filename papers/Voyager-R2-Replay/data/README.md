# Sources and transformations

**REST2 is a computational data set.** Paul Robustelli, [IDP Replica Exchange with Solute Tempering (REST2) Tutorial](https://doi.org/10.5281/zenodo.14799045), CC BY 4.0 ([license](https://creativecommons.org/licenses/by/4.0/)). [Companion tutorial](https://github.com/paulrobustelli/IDP_REST_tutorial). We used only prod.log. See [original metadata](../literature/14799045.json) and [our verified extraction](../checks/rest2_parse.json). Files in this folder derived from the log retain the CC BY 4.0 attribution. We encoded the accepted adjacent exchanges at each scheduled attempt as nine zero/one columns. The offset records the parity of the first eligible edges. No coordinates, exchange energies or conversion to laboratory time are implied.

From the Voyager-R2 root, optional refresh of the original log:

~~~sh
curl -fL --retry 2 https://zenodo.org/api/records/14799045/files/prod.log/content -o data/prod.log
python code/rest2_parse.py
~~~

The log is 137389580 bytes, SHA-256 6519f523369cb9a5dcbf18661d2421cbd802db5903a51db7c54c2a17ecc96840. The numerical Replay edition includes data/rest2.npz. The Claude reading edition omits the log reduction. Its arrays reproduce the control without a network connection. Run python code/rest2_control.py from the R2 root. The audit metadata table lists every alternative source assessment. No simulator output is a measurement of a physical effect.

