from face.prng_repl import * 
import unittest

### lone file test 
"""
py -m tests.test_prng_repl  
"""
###
class PRNGIOStatsMethods(unittest.TestCase):

    """
    case of invalid PRNG replication command 
    """
    def test__SBPRNGReplicator__exec__case1(self):

        S = [['mdrgen']]
        R = SBPRNGReplicator(S)
        try:
            R.exec()
            assert False 
        except:
            assert True  

    """
    checks that replicator produces the same PRNG, given the same command.
    """
    def test__SBPRNGReplicator__exec__case2(self):

        # check that replication command works 
        S = [[45.67,934.1,-765.6,9007.6],['optri'],['+','%',1],['mdrgen']]  
        R = SBPRNGReplicator(S)
        G = None 
        try:
            G = R.exec()
            assert False 
        except:
            assert True  

        q = list(np.round([G() for _ in range(10)],5))
        assert q == [5699,2939,2588,3050,2300,1776,3493,4148,4022,2821] 

        # check for repeated sequence of values 
        R2 = SBPRNGReplicator(S)
        G2 = R2.exec() 

        q2 = list(np.round([G2() for _ in range(10)],5))
        assert q == q2 

    """
    checks that replicator can execute valid replication command.
    """
    def test__SBPRNGReplicator__exec__case3(self):
        S = [[45.67,934.1,-765.6,9007.6],['optri'],[(-10,10)],['+','%',1],['mdrgen'],[(40,5000)]]  
        R = SBPRNGReplicator(S)

        G = R.exec()
        q = list(np.round([G() for _ in range(10)],5))
        assert q == [2151,2264,4117,407,4533,749,299,470,4117,2561] 

    """
    checks that PRNG replication commands are correctly generated.
    """
    def test__SBPRNGReplicator__exec__case4(self):
        
        # subcase 1 
        prg = prg__LCG(45.67,934.1,-765.6,9007.6)
        prng_chain_length = 7 
        merge_ratio = 0.3 

        S2 = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
            merge_ratio,prg)
        
        assert S2 == [[636.997, 500.1327, 747.93507, 1045.47], ['qval'], \
            ['/', '*', 1], ['rch'], ['%', 1], ['fit22'], ['afs'], \
            ['+', '/', 1], ['cshift'], ['%', '/', -1], ['mdrgen']]
        d2 = PRNG_repl_parameters_to_frequency_map(S2) 
        assert d2['lcg'] + d2['p-random'] == 7 
        assert d2['merge'] == 4 

        # subcase 2 
        merge_ratio = 0.6 
        S3 = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
            merge_ratio,prg)
        assert S3 == [[2437.94963, 966.40275, 1517.54057, 5641.55051], ['udls'], \
            ['%', 1], ['pid'], ['udls'], ['-', '*', '%', -1], ['qval'], ['mdrgen'], \
            ['fit22']]

        d3 = PRNG_repl_parameters_to_frequency_map(S3) 
        assert d3['lcg'] + d3['p-random'] == 7 
        assert d3['merge'] == 2 

        # subcase 3 
        merge_ratio = 1.0  
        S4 = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
            merge_ratio,prg)
        assert S4 == [[1159.50545, 1416.44127, 515.08891, 1676.87644], ['udls'], \
            ['+', '/', '*', -1], ['gg'], ['-', -1], ['lcg'], ['/', '-', '%', 1], \
            ['mdrgen'], ['/', 1], ['afs'], ['%', '+', '/', -1], ['pid']]

        d4 = PRNG_repl_parameters_to_frequency_map(S4) 
        assert d4['lcg'] + d4['p-random'] == 7 
        assert d4['merge'] == 5 

        # subcase 4 
        prng_chain_length = 5
        merge_ratio = 0.4 
        S5 = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
            merge_ratio,prg)
        d5 = PRNG_repl_parameters_to_frequency_map(S5) 
        assert d5['lcg'] + d5['p-random'] == 5 
        assert d5['merge'] == 1 

    def test__SBPRNGReplicator__exec__case5(self):
        prg = prg__LCG(67.67,-534.1,31.6,19007.6)
        prng_chain_length = 4 
        merge_ratio = 0.3 

        L = [] 

        for _ in range(5): 
            S = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
                merge_ratio,prg)
            R = SBPRNGReplicator(S)
            G = R.exec() 
            L_ = [G() for _ in range(10)] 
            L.append(L_) 

        L = np.round(L) 
        L = np.asarray(L,dtype=float)
        L_ans = np.array([[ 2.98500000e+03,  1.27700000e+04,  1.35500000e+04,
                1.47390000e+04,  1.11740000e+04,  1.13130000e+04,
                1.27610000e+04,  1.17370000e+04,  1.09610000e+04,
                1.14920000e+04],
            [ 1.63590000e+04,  1.07720000e+04,  1.12120000e+04,
                1.08140000e+04,  1.08340000e+04,  1.10400000e+04,
                1.10700000e+04,  1.09620000e+04,  1.10530000e+04,
                1.10880000e+04],
            [ 1.44605511e+09,  2.48982997e+09,  1.44605468e+09,
                2.48982053e+09,  1.44614054e+09,  1.44605435e+09,
                2.48981647e+09,  1.44605461e+09,  1.44605497e+09,
                1.44605436e+09],
            [ 0.00000000e+00, -0.00000000e+00,  0.00000000e+00,
                0.00000000e+00,  0.00000000e+00,  0.00000000e+00,
                0.00000000e+00, -1.00000000e+00,  0.00000000e+00,
                0.00000000e+00],
            [ 1.83090000e+04,  8.06200000e+03,  7.93200000e+03,
                8.82600000e+03,  7.73000000e+03,  8.31800000e+03,
                6.66800000e+03,  8.84300000e+03,  8.16800000e+03,
                6.82600000e+03]])

        assert np.all(np.isclose(L,L_ans))

        prg = prg__LCG(67.67,-534.1,31.6,19007.6)
        prng_chain_length = 4 
        merge_ratio = 0.3 

        L2 = [] 

        for _ in range(5): 
            S = SBPRNGReplicator.generate_prng_repl_parameters(prng_chain_length,\
                merge_ratio,prg)
            R = SBPRNGReplicator(S)
            G = R.exec() 
            L_ = [G() for _ in range(10)] 
            L2.append(L_) 

        L2 = np.round(L2) 
        assert np.all(np.isclose(L,L2))

    """
    demonstrates a case where the same replication instruction produces 
    PRNGs with different outputs.

    Suspect of problem is technical Python floating point calculations.
    """
    def test__SBPRNGReplicator__exec__case6(self):
        X2 = [[1020.11925, 988.75297, 791.05202, 1279.74101], ['idforest'], \
            ['lcg'],['ssino'],['+', -1],[(-1000,1000)],['idforest'],[(-1000,1000)]]

        S0 = SBPRNGReplicator(X2)
        H0 = S0.exec()

        S1 = SBPRNGReplicator(X2)
        H1 = S1.exec()

        S2 = SBPRNGReplicator(X2)
        H2 = S2.exec()

        S3 = SBPRNGReplicator(X2)
        H3 = S3.exec()

        r0_ = np.round([H0() for _ in range(10)],5) 
        r1_ = np.round([H1() for _ in range(10)],5) 
        r2_ = np.round([H2() for _ in range(10)],5) 
        r3_ = np.round([H3() for _ in range(10)],5) 

        assert not np.any(np.isclose(r0_,r1_))
        assert not np.any(np.isclose(r1_,r2_))
        assert not np.any(np.isclose(r2_,r3_))


        

if __name__ == '__main__':
    unittest.main()