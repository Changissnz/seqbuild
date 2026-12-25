from .easy_gen_struct import * 

"""
determines what PRNG replication operation the list `x` describes.

return:
- 'merge'|'lcg'|'range'|'p-random'
"""
def parameters_to_PRNG_repl_op(x):
    assert type(x) == list 

    l = len(x) 

    # case: merge operation 
    op_str = set(ARITHMETIC_OP_STR_MAP.keys())
    if len(set(x).intersection(op_str)) > 0: 
        assert len(x) >= 2 
        for x_ in x[:-1]:  
            assert x_ in op_str
        assert x[-1] in {-1,1} 
        return "merge"

    # case: LCG 
    if l == 4: 
        for x_ in x: 
            assert is_number(x_,{complex,np.complex64,np.complex128})
        return "lcg" 

    # two cases: 
    if l == 1: 
        # case: range constraint on previous PRNG output 
        if type(x[0]) in {tuple,list}: 
            assert is_valid_range(x[0],True,False) or is_valid_range(x[0],False,False) 
            return "range"

        # case: P-random generator of Seqbuild
        assert x[0] in DEFAULT_TBCLF_STRUCT_NAMES 
        assert x[0] != "shadow" 
        return "p-random" 

    raise ValueError 

def PRNG_repl_parameters_to_frequency_map(parameters):
    return Counter([parameters_to_PRNG_repl_op(p) for p in parameters])

DEFAULT_SBPRNG_REPL_LCG_MODULO_RANGE = [999.8,10**5+3.4545] 
DEFAULT_SBPRNG_REPL_NUM_MERGE_OPS_RANGE = [1,4] 

DEFAULT_SBPRNG_REPL_RANGED_MODULO_MIN_RANGE = [-50000,50000] 
DEFAULT_SBPRNG_REPL_RANGED_MODULO_MAX_MULTIPLIER_RANGE = [2,50]

"""
A class to replicate any PRNG in Seqbuld that is produced through: 
- a standard linear congruential generator,
- a more advanced SeqBuild PRNG that is generated using a PRNG 
  parameter (done through function<one_X_random_struct>),
- the merging of two or more PRNGs, in the running PRNG chain. 

The `param_seq` is a sequence of elements that instruct this class on 
how to reproduce the PRNG, in question. 

NOTE: 
The function<one_X_random_struct> simplifies the process for 
instantiating many of the SeqBuild PRNGs, virtually all of which 
require more than one parameter to instantiate. 

NOTE:
Many of the SeqBuild PRNGs cannot be cloned into other instances through 
the simple Python standard library function `deepcopy`. This replicator 
can clone any SeqBuild PRNG, given the condition that they can be properly 
described by a parameter sequence. And the parameter sequence, in turn, has 
to follow rules specific to this replicator. 

NOTE:
There are cases of the same replication instruction that produces different 
PRNGs, based on those PRNGs' differing outputs. This is most likely due to 
Python's floating point problem. As of this time, developer has not gone 
in-depth to the cause of this. 

For example, a subcase of instructions I that leads to this replication problem 
involves a generator G that uses a generator G_0, such that G_0 is a merging 
of two or more generators through a series of pairwise operators. G_0 is 
frequently an 'unstable' source generator, thereby leading to different 
versions of G produced over multiple replications by I. 
"""
class SBPRNGReplicator:

    """
    param_seq := list, every element is a list containing values for one of these:
            [0] four real numbers (LCG),
            [1] vector of merge operators ('+','-','/','*','%'), accompanied by a 
                1 (forward) or -1 (backward) at the end that specifies the direction 
                of merging the present generators in the current chain.  
            [2] name of Seqbuild generator (see section<PRNG Categories in Comm Lang>).
    """
    def __init__(self,param_seq): 
        assert type(param_seq) == list 

        S = [] 
        for x in param_seq: 
            s = parameters_to_PRNG_repl_op(x)
            S.append(s) 

        self.param_seq = param_seq
        self.op_seq = S 

        self.gen_seq = [] 

        self.index = 0 
        self.fin_stat = self.index >= len(self.param_seq)
        return 

    def exec(self): 
        while not self.fin_stat:
            next(self) 
        return self.gen_seq[-1] 

    def __next__(self): 

        if self.fin_stat: 
            return 

        if self.index >= len(self.param_seq):
            self.fin_stat = True 
            return 

        p,o = self.param_seq[self.index],self.op_seq[self.index] 
        if o == "p-random": 
            x = self.out_one_P_random_gen(deepcopy(p))
            self.gen_seq.append(x) 
        elif o == "lcg":
            x = self.out_one_LCG(deepcopy(p)) 
            self.gen_seq.append(x) 
        elif o == "range":
            self.apply_range_constraint(deepcopy(p)) 
        else: 
            self.merge_gens(deepcopy(p)) 

        self.index += 1 
        return

    def out_one_P_random_gen(self,P):
        assert len(self.gen_seq) > 0 
        prg = self.gen_seq[-1]
        return MAIN_method_for_object(one_P_random_struct(P[0],prg)) 

    def out_one_LCG(self,P): 
        return prg__LCG(P[0],P[1],P[2],P[3])

    def apply_range_constraint(self,P): 
        assert len(self.gen_seq) > 0 
        q = MAIN_method_for_object(self.gen_seq.pop(-1)) 
        q = wrap_ranged_modulo_over_generator(q,P[0])
        self.gen_seq.append(q)
        return

    def merge_gens(self,P): 
        assert len(self.gen_seq) >= 2 
        q = P.pop(-1) 
        if q == 1: q = 0 

        p = self.gen_seq.pop(q) 

        # either forward or backward composition 
        i = 0 
        l = len(P) 
        while len(self.gen_seq) > 0:
            p2 = self.gen_seq.pop(q) 

            op_func = ARITHMETIC_OP_STR_MAP[P[i]] 
            p = merge_two_prgs(p,p2,op_func) 
            i = (i + 1) % l 

        self.gen_seq.append(p) 
        return 

    @staticmethod
    def generate_prng_repl_parameters(prng_chain_length,merge_ratio:float,prg,\
        add_default_range_constraint:bool=False):  

        assert type(prng_chain_length) == int and prng_chain_length > 0 
        assert 0. <= merge_ratio <= 1. 

        P = []

        first = SBPRNGReplicator.default_generate_lcg_parameters(prg) 
        P.append(first) 

        gen_seq_sz = 1 
        i = 1 

        possible_prng_structs = sorted(set(DEFAULT_TBCLF_STRUCT_NAMES) - {"shadow"}) 
        while i < prng_chain_length:

            if gen_seq_sz > 1: 
                q = prg_decimal(prg,[0.,1.]) 
                # case: merge operation on previous
                if q < merge_ratio: 
                    op_seq = SBPRNGReplicator.default_generate_merge_ops_parameters(prg)
                    P.append(op_seq) 
                    gen_seq_sz = 1 
                    continue 

            # case: choose P-random struct 
            i2 = int(prg()) % len(possible_prng_structs)
            y = possible_prng_structs[i2] 
            P.append([y])
            gen_seq_sz += 1 
            i += 1 

        if add_default_range_constraint: 
            r = SBPRNGReplicator.default_generate_range_constraint(prg) 
            P.append([r]) 
        return P 

    @staticmethod
    def default_generate_lcg_parameters(prg):
        # first PRNG is an LCG 
        lcg_modulo = round(modulo_in_range(prg(),DEFAULT_SBPRNG_REPL_LCG_MODULO_RANGE),5)
        q = [round(prg() % lcg_modulo,5) for _ in range(3)]
        return q + [lcg_modulo]

    @staticmethod
    def default_generate_merge_ops_parameters(prg):
        q = modulo_in_range(int(prg()),DEFAULT_SBPRNG_REPL_NUM_MERGE_OPS_RANGE) 
        prg_ = prg__single_to_int(prg)
        op_seq = sorted(ARITHMETIC_OP_STR_MAP.keys())
        op_seq = prg_choose_n(op_seq,q,prg_,True)
        x = 1 if int(prg()) % 2 else -1 
        return op_seq + [x] 

    @staticmethod
    def default_generate_range_constraint(prg): 
        minimum = round(modulo_in_range(prg(),DEFAULT_SBPRNG_REPL_RANGED_MODULO_MIN_RANGE),5)
        max_mult = round(modulo_in_range(prg(),\
            DEFAULT_SBPRNG_REPL_RANGED_MODULO_MAX_MULTIPLIER_RANGE),5)

        max_diff = abs(minimum * max_mult) 

        return (minimum,round(minimum + max_diff,5)) 