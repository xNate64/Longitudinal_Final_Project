/* Nathaniel Simone
   STA5197 Final Project */

/* Input the data to SAS from a .txt file. Ignore the first line. */
/* bundle: 99 rows (33 children) sampled from obesity.txt, inlined as datalines */
data obese;
	input ID Sex Baseline_Age Current_Age Occasion Obesity;
	datalines;
5 0 6 6 1 1
5 0 6 8 2 1
5 0 6 10 3 1
152 0 12 12 1 1
152 0 12 14 2 1
152 0 12 16 3 .
299 0 12 12 1 1
299 0 12 14 2 .
299 0 12 16 3 .
446 0 10 10 1 0
446 0 10 12 2 0
446 0 10 14 3 1
593 0 8 8 1 0
593 0 8 10 2 0
593 0 8 12 3 0
740 0 10 10 1 0
740 0 10 12 2 0
740 0 10 14 3 0
887 0 12 12 1 0
887 0 12 14 2 0
887 0 12 16 3 0
1034 0 14 14 1 0
1034 0 14 16 2 0
1034 0 14 18 3 0
1181 0 12 12 1 0
1181 0 12 14 2 0
1181 0 12 16 3 .
1328 0 6 6 1 0
1328 0 6 8 2 .
1328 0 6 10 3 0
1475 0 10 10 1 0
1475 0 10 12 2 .
1475 0 10 14 3 .
1622 0 14 14 1 0
1622 0 14 16 2 .
1622 0 14 18 3 .
1769 0 12 12 1 .
1769 0 12 14 2 1
1769 0 12 16 3 .
1916 0 6 6 1 .
1916 0 6 8 2 0
1916 0 6 10 3 0
2063 0 6 6 1 .
2063 0 6 8 2 0
2063 0 6 10 3 .
2210 0 6 6 1 .
2210 0 6 8 2 .
2210 0 6 10 3 1
2357 0 8 8 1 .
2357 0 8 10 2 .
2357 0 8 12 3 0
2504 1 8 8 1 1
2504 1 8 10 2 1
2504 1 8 12 3 1
2651 1 14 14 1 1
2651 1 14 16 2 1
2651 1 14 18 3 .
2798 1 12 12 1 1
2798 1 12 14 2 .
2798 1 12 16 3 .
2945 1 14 14 1 0
2945 1 14 16 2 1
2945 1 14 18 3 .
3092 1 8 8 1 0
3092 1 8 10 2 0
3092 1 8 12 3 0
3239 1 10 10 1 0
3239 1 10 12 2 0
3239 1 10 14 3 0
3386 1 12 12 1 0
3386 1 12 14 2 0
3386 1 12 16 3 0
3533 1 14 14 1 0
3533 1 14 16 2 0
3533 1 14 18 3 0
3680 1 12 12 1 0
3680 1 12 14 2 0
3680 1 12 16 3 .
3827 1 10 10 1 0
3827 1 10 12 2 .
3827 1 10 14 3 0
3974 1 10 10 1 0
3974 1 10 12 2 .
3974 1 10 14 3 .
4121 1 14 14 1 0
4121 1 14 16 2 .
4121 1 14 18 3 .
4268 1 10 10 1 .
4268 1 10 12 2 0
4268 1 10 14 3 1
4415 1 8 8 1 .
4415 1 8 10 2 0
4415 1 8 12 3 0
4562 1 10 10 1 .
4562 1 10 12 2 0
4562 1 10 14 3 .
4709 1 6 6 1 .
4709 1 6 8 2 .
4709 1 6 10 3 0
;
run;

/* Add a random intercept into a model to account for within subject variablility */
proc nlmixed data=obese method=gauss qpoints=10;
	dummy1=0; 
	dummy2=0; 
	dummy3=0; 

	if occasion = 1 then dummy1 = 1;
	if occasion = 2 then dummy2 = 1;
	if occasion = 3 then dummy3 = 1;

	parms b01=0 b02=0 b03=0 b11=0 b12=0 b13=0 b2=0 sb2=1;
	eta = b01*dummy1+b02*dummy2+b03*dummy3+b11*sex*dummy1+b12*sex*dummy2+b13*sex*dummy3+b2*baseline_age+bi;
	m=exp(eta)/(1+exp(eta));
	random bi ~ normal(0,sb2) subject=ID;
	model obesity ~ binary(m);
run;
