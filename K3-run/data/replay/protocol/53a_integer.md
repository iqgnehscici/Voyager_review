# Integer range correction before G10 scoring

The 64 inputs were acquired and the full receipt was logged. The provenance summary was seen. The first attempt to export the integer matrices stopped inside the diagnostic direct launch-pair sum. No tables were written or scored. The same protective exception is captured in audit/duo_guard.log. The large, conservative upper bound on a sum with an extra factor of 30 does not prove an overflow occurred. It prevents one. An artificial placement test before the lock had not triggered it.

Use code/duo_export_big.py for the export, replacing only the auxiliary diagnostic sum of squared differences and range guard with an explicit sum of all differences squared in Python integers. Keep the exact three equalities, all dense comparisons, blind scores, inputs, rules, and all previous files unchanged. Audit this amendment against audit/duo_fix.diff. SHA-256 for audit/duo_amend.sha256 will be logged before rerunning the diagnostic or scoring. This note neither changes the roster nor authorizes a replacement.

----GPT
