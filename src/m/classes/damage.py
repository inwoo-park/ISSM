from fielddisplay import fielddisplay
from project3d import project3d
from checkfield import checkfield
from WriteData import WriteData
from structtoobj import structtoobj
from matdamageice import matdamageice
import numpy as np


class damage(object):
    """
    DAMAGE class definition

       Usage:
          damage = damage()
    """

    def __init__(self, *args):  # {{{
        #damage:
        self.isdamage = 0
        self.D               = np.nan
        self.law             = np.nan
        self.spcdamage       = np.nan
        self.max_damage      = np.nan
        self.critical_damage = np.nan

        #numerical
        self.stabilization  = np.nan
        self.shock_capture= 0
        self.maxiter = np.nan
        self.restol  = np.nan
        self.reltol  = np.nan
        self.abstol  = np.nan
        self.elementinterp = ''

        #general parameters for evolution law:
        self.stress_threshold = np.nan
        self.stress_ubound    = np.nan
        self.kappa = np.nan
        self.c1 = np.nan
        self.c2 = np.nan
        self.c3 = np.nan
        self.c4 = np.nan
        self.healing = np.nan
        self.isdamage_exponent = 0
        self.isPeff            = 0
        self.iseffective_stress= 0
        self.equiv_stress = np.nan
        self.requested_outputs = []

        self.equiv_stress_alpha = 0 # For hayhurst
        self.equiv_stress_beta  = 0 # For hayhurst
        self.equiv_stress_mu    = 0 # For Coulomb

        if not len(args):
            self.setdefaultparameters()
        elif len(args) == 1:
            self.setdefaultparameters()
            self = structtoobj(self, args[0])
        else:
            raise RuntimeError("constructor not supported")
    # }}}

    def __repr__(self):  # {{{
        s = '   Damage:\n'
        s += "{}\n".format(fielddisplay(self, "isdamage", "is damage mechanics being used? [0 (default) or 1]"))
        if self.isdamage:
            s += "{}\n".format(fielddisplay(self, "D", "damage tensor (scalar for now)"))
            s += "{}\n".format(fielddisplay(self, "law", "damage law ['0: analytical', '1: pralong', '4: linear', '10: no source (debugging)']"))
            s += '{}\n'.format(fielddisplay(self, "spcdamage", "damage constraints (NaN means no constraint)"))
            s += "{}\n".format(fielddisplay(self, "max_damage", "maximum possible damage (0 <=max_damage < 1)"))
            s += "{}\n".format(fielddisplay(self, "critical_damage",'critical damage. When D > D_crit is satisfied, D reaches maximum damage. (default: 1-1e-6; Duddu et al., 2013)'))
            s += "{}\n".format(fielddisplay(self, "stabilization", "0: no stabilization, 1: artificial diffusion, 2: streamline upwinding, 4: flux corrected transport, 5: SUPG1, 6: SUPG2"))
            s += "{}\n".format(fielddisplay(self, 'shock_capture', 'discontinuity (or shock) capturing in SUPG using YZbeta. 0: off, 1: YZbeta (default: 0)'))
            s += "{}\n".format(fielddisplay(self, "maxiter", "maximum number of non linear iterations"))
            s += "{}\n".format(fielddisplay(self, "elementinterp", "interpolation scheme for finite elements [''P1'', ''P2'']"))
            s += "{}\n".format(fielddisplay(self, "stress_threshold", "stress threshold for damage initiation (Pa)"))
            s += "{}\n".format(fielddisplay(self, "stress_ubound", "stress upper bound for damage healing (Pa), arctan law"))
            s += "{}\n".format(fielddisplay(self, "kappa", "ductility parameter for stress softening and damage [ > 1]"))
            if self.law in [0, 2, 3]:
                s += "%s\n" % fielddisplay(self, "c1", "damage parameter 1 ")
                s += "%s\n" % fielddisplay(self, "c2", "damage parameter 2 ")
                s += "%s\n" % fielddisplay(self, "c3", "damage parameter 3 ")
                s += "%s\n" % fielddisplay(self, "c4", "damage parameter 4 ")
            elif self.law == 1:
                s += '\n'
                s += '\n   Damage source term in Pralong et al. (2005)'
                s += '\n   f_D = c1 * max((sigma_cr - sigma_th),0)^c2 (1-D)^{k_sigma}'
                s += '\n   exponent in damage term, k_sigma'
                s += '\n   0 : c3'
                s += '\n   1 : k1 * (sqrt(max(s_inv1,0)) - healing * sqrt(max(-s_inv1,0)))'
                s += '\n   2 : k1 + k2 * s_inv1 (if s_inv1 >=0, tension), k2 + k3 * s_inv1 (if s_inv1 < 0, compression)'
                s += '\n   3 : k1 + k2 * s_inv1'
                s += '\n'
                s += '{}\n'.format(fielddisplay(self, 'c1', 'damage parameter 1 '))
                s += '{}\n'.format(fielddisplay(self, 'c2', 'damage parameter 2 '))
                s += '{}\n'.format(fielddisplay(self, 'c3', 'damage parameter 3 '))
                s += '{}\n'.format(fielddisplay(self,'isdamage_exponent','damage exponent parameter (k_sigma). 0: constant, 1: Pralong (2005), 2: (deprecated) Duddu et al. (2012) 3: Duddu et al. (2020)'))
            elif self.law == 4:
                s += '{}\n'.format(fielddisplay(self, 'c1', 'damage parameter 1 ( F = c1 * max( stress_equiv - stress_threshold, 0)'))

            s += '{}\n'.format(fielddisplay(self,'healing','damage healing parameter'))
            s += '{}\n'.format(fielddisplay(self,'equiv_stress','0: von Mises, 1: max prinecipal, 2: Hayhurst criterion 3: Coulomb'))

            if self.law == 1:
                if self.equiv_stress in [0, 1, 2]:
                    s += '\n'
                    s += '   Hayhurst criterion (including Maximum principal stress (MPS) and von Mises (VM)\n'
                    s += '      sigma_equiv = alpha*sigma_1 + beta*sigma_{VM} + (1-alpha-beta)*(sigma_1+sigma_2+sigma_3)\n'
                    s += '      sigma_i : principal stress value\n'
                    s += '      sigma_1 : maximum principal stress (MPS)\n'
                    s += '      sigma_{VM} : von Mises (VM)\n'
                    s += '\n'
                    s += '{}\n'.format(fielddisplay(self,'equiv_stress_alpha','alpha parameter for Hayhurst criterion (default: 0.21)'))
                    s += '{}\n'.format(fielddisplay(self,'equiv_stress_beta','beta parameter for Hayhurst criterion (default: 0.63)'))
                elif self.equiv_stress==3:
                    s += '\n'
                    s += '   Coulomb criterion\n'
                    s += '     sigma_equiv = (sigma_1 - sigma_3)/2 + mu (sigma_1 + sigma_3)/2\n'
                    s += '     sigma_i : principal stress value\n'
                    s += '\n'
                    s += '{}\n'.format(fielddisplay(self,'equiv_stress_mu','mu parameter for Coulomb criterion (default: 0.1)'))

            s += '\n'
            s += '{}\n'.format(fielddisplay(self,'isPeff','considering water pressure at base. 0: off, 1: on (default: 0)'))
            s += '{}\n'.format(fielddisplay(self,'iseffective_stress','how to compute effective stress term? 0: pralong 2005, 1: keller 2014 (default: 1)'))
            s += '{}\n'.format(fielddisplay(self,'requested_outputs','additional outputs requested'))

        return s
    # }}}

    def extrude(self, md):  # {{{
        self.D = project3d(md, 'vector', self.D, 'type', 'node')
        self.spcdamage = project3d(md, 'vector', self.spcdamage, 'type', 'node')
        return self
    # }}}

    def setdefaultparameters(self):  # {{{
        #damage parameters:
        self.isdamage = 0
        self.D = 0
        self.law = 0
        self.max_damage = 1 - 1e-5  #if damage reaches 1, solve becomes singular, as viscosity becomes nil
        self.critical_damage = 1-1e-6 # If damage value > damage_critical, make D value as Dmax.

        #Type of stabilization used
        self.stabilization = 1 # 1: artificial diffusion
        self.shock_capture = 0 # capturing shock in SUPG

        #Maximum number of iterations
        self.maxiter = 100
        self.restol  = 0.001 # 0.1% 
        self.reltol  = np.nan # not applied
        self.abstol  = np.nan # not applied

        #finite element interpolation
        self.elementinterp = 'P1'

        #damage evolution parameters
        self.stress_threshold = 1.3e5
        self.stress_ubound = 0
        self.kappa = 2.8

        # Pralong 2005
        self.c1 = 1.38e-9
        self.c2 = 0.43
        self.c3 = 1e-3
        self.c4 = 0 # FIXME: Which value should be assigned here?

        self.healing = 0
        self.equiv_stress = 0 # von Mises

        # 0: constant
        # 1: Pralong 2005
        # 2: Duddu 2020
        self.isdamage_exponent=0
        self.isPeff=1

        # 0: pralong 2005: \tilde{sigma} = (tau - P)/(1-D)
        # 1: keller 2014 : \tilde{sigma} = tau/(1-D) - P
        self.iseffective_stress = 1

        # Criterion of Hayhurst (Pralong 2005)
        self.equiv_stress_alpha=0.21
        self.equiv_stress_beta =0.63

        # Criterion of Colomb (Vaughan 1993)
        # 0.1 : Vaughan 1993
        # 0.3 : Well-Morans 2025
        self.equiv_stress_mu=0.3

        #output default:
        self.requested_outputs = ['default']

        return self
    # }}}

    def defaultoutputs(self, md):  # {{{
        if md.mesh.domaintype().lower() == '2dhorizontal':
            list = ['DamageDbar']
        else:
            list = ['DamageD']
        return list
    # }}}

    def checkconsistency(self, md, solution, analyses):  # {{{
        md = checkfield(md, 'fieldname', 'damage.isdamage', 'numel', [1], 'values', [0, 1])
        if self.isdamage:
            #Check class of md.materials
            if not isinstance(md.materials,matdamageice):
                raise Exception('Error: Invalid class of md.materials (=%s). md.materials should be a subclass of "matdamageice".'%(type(md.materials)))

            md = checkfield(md, 'fieldname', 'damage.law', 'numel', [1], 'values', [0, 1, 2, 4, 5, 6, 10])
            if self.law == 1:
                if not (isinstance(md.mesh,mesh2dvertical) | isinstance(md.mesh,mesh3dprisims)):
                    raise Exception("Error: Damage law with 1 (Pralong et al., 2005) is only allowed in 'mesh2dvertical' and 'mesh3dprisims")

                # NOTE: isdamage_exponent is only for law=1 (pralong)
                # FIXME: isdamage_exponent = 2 not supported yet. Fix it later
                md = checkfield(md, 'fieldname', 'damage.isdamage_exponent', 'numel', [1], 'values',[0, 1, 3])


            md = checkfield(md, 'fieldname', 'damage.D', '>=', 0, '<=', self.max_damage, 'size', [md.mesh.numberofvertices])
            md = checkfield(md, 'fieldname', 'damage.spcdamage', 'Inf', 1, 'timeseries', 1)
            md = checkfield(md, 'fieldname', 'damage.max_damage', '<', 1, '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.critical_damage', '<', 1, '>=', 0)

            md = checkfield(md, 'fieldname', 'damage.stabilization', 'numel', [1], 'values', [0, 1, 2, 3, 4, 5, 6, 10])
            md = checkfield(md, 'fieldname', 'damage.shock_capture', 'numel', [1], 'values', [0, 1, 2])

            md = checkfield(md, 'fieldname', 'damage.maxiter', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.restol', 'size', [1], '>', 0)
            md = checkfield(md, 'fieldname', 'damage.reltol', 'size', [1])
            md = checkfield(md, 'fieldname', 'damage.abstol', 'size', [1])

            md = checkfield(md, 'fieldname', 'damage.elementinterp', 'values', ['P1', 'P2'])
            md = checkfield(md, 'fieldname', 'damage.stress_threshold', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.stress_ubound', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.kappa', '>', 1)
            md = checkfield(md, 'fieldname', 'damage.healing', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.c1', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.c2', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.c3', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.c4', '>=', 0)
            md = checkfield(md, 'fieldname', 'damage.isPeff', 'numel', [1], 'values', [0, 1])
            md = checkfield(md, 'fieldname', 'damage.iseffective_stress', 'numel', [1], 'values', [0, 1])
            md = checkfield(md, 'fieldname', 'damage.equiv_stress', 'numel', [1], 'values', [0, 1, 2, 3])

            md = checkfield(md, 'fieldname', 'damage.equiv_stress_alpha','numel',[1],'<=',1,'>=',0)
            md = checkfield(md, 'fieldname', 'damage.equiv_stress_beta', 'numel',[1],'<=',1,'>=',0)
            md = checkfield(md, 'fieldname', 'damage.equiv_stress_mu',   'numel',[1],'<=',1,'>=',0)

            md = checkfield(md, 'fieldname', 'damage.requested_outputs', 'stringrow', 1)
        elif self.law != 0:
            if (solution == 'DamageEvolutionSolution'):
                raise RuntimeError('Invalid evolution law (md.damage.law) for a damage solution')

        return md
    # }}}

    def marshall(self, prefix, md, fid):  # {{{
        WriteData(fid, prefix, 'object', self, 'fieldname', 'isdamage', 'format', 'Boolean')
        if self.isdamage:
            WriteData(fid, prefix, 'name', 'md.damage.model', 'data', 1, 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'law', 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'D', 'format', 'DoubleMat', 'mattype', 1)
            WriteData(fid, prefix, 'object', self, 'fieldname', 'spcdamage', 'format', 'DoubleMat', 'mattype', 1, 'timeserieslength', md.mesh.numberofvertices + 1, 'yts', md.constants.yts)
            WriteData(fid, prefix, 'object', self, 'fieldname', 'max_damage', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'critical_damage', 'format', 'Double')

            WriteData(fid, prefix, 'object', self, 'fieldname', 'stabilization', 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'shock_capture', 'format', 'Integer')

            WriteData(fid, prefix, 'object', self, 'fieldname', 'maxiter', 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'reltol', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'restol', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'abstol', 'format', 'Double')
            WriteData(fid, prefix, 'name', 'md.damage.elementinterp', 'data', self.elementinterp, 'format', 'String')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'stress_threshold', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'stress_ubound', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'kappa', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'c1', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'c2', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'c3', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'c4', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'healing', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'equiv_stress', 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'equiv_stress_alpha', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'equiv_stress_beta', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'equiv_stress_mu', 'format', 'Double')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'isdamage_exponent', 'format', 'Integer')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'isPeff', 'format', 'Boolean')
            WriteData(fid, prefix, 'object', self, 'fieldname', 'iseffective_stress', 'format', 'Integer')

        #process requested outputs
        outputs = self.requested_outputs
        outputs = [output for output in outputs if output != 'default']
        if len(outputs) != len(self.requested_outputs):
            outputs += self.defaultoutputs(md)
        if self.isdamage:
            WriteData(fid, prefix, 'data', outputs, 'name', 'md.damage.requested_outputs', 'format', 'StringArray')
    # }}}
