import IMP
import IMP.test
import IMP.npctransport
from test_util import *

radius=5


class ConeTests(IMP.test.TestCase):
    def _randomize(self, rbs, sites, bb):
        '''
        randomize reference frames of rbs such that each rb and
        its first site are not too far or too close to all other
        rbs or their first sites.
        '''
        for rb in rbs:
            tr= IMP.algebra.get_random_vector_in(bb)
            r= IMP.algebra.get_random_rotation_3d()
            trans= IMP.algebra.Transformation3D(r, tr)
            rb.set_reference_frame(IMP.algebra.ReferenceFrame3D(trans))

        for i in range(len(rbs)):
            ok=False
            failures=0
            while not ok:
                tr= IMP.algebra.get_random_vector_in(bb)
                r= IMP.algebra.get_random_rotation_3d()
                trans= IMP.algebra.Transformation3D(r, tr)
                rbs[i].set_reference_frame(IMP.algebra.ReferenceFrame3D(trans))
                ok=True
                for orb, s in zip(rbs[0:i], sites[0:i]):
                    if failures>500:
                        return self._randomize(rbs, sites, bb) # retry
                    d= IMP.core.get_distance(IMP.core.XYZR(rbs[i]),
                                             IMP.core.XYZR(orb))
                    if d <0 or d >radius:
                        failures+=1
                        ok=False
                        break
                    sp=rbs[i].get_reference_frame().get_global_coordinates(sites[i][0].get_center())
                    spo= orb.get_reference_frame().get_global_coordinates(s[0].get_center())
                    ds= IMP.algebra.get_distance(sp, spo)
                    if ds > (radius/2.0):
                        failures+=1*ds/(radius/2.0)
#                        print("i=",i, "d=", d, "dsites=", ds, "failures", failures)
                        ok=False

    def _show(self, rbs, sites, w):
        for i,r in enumerate(rbs):
            g= IMP.npctransport.SitesGeometry(r, sites[i])
            w.add_geometry(g)

    def test_sites_pair_score(self):
        """Check sites pair score"""
        print("Check sites pair score")
        m= IMP.Model()
        m.set_log_level(IMP.SILENT)
        rb0= create_rb(m,radius)
        rb1= create_rb(m,radius)
        bb= IMP.algebra.get_cube_3d(15)
        s0=[IMP.algebra.Sphere3D(IMP.algebra.Vector3D(radius, 0, 0), 0.0)]
        s1=[IMP.algebra.Sphere3D(IMP.algebra.Vector3D(0, radius, 0), 0.0)]
        r_sites = 100 # site interaction range
        k_sites = 10 # site interaction constant
        r_nonspec_atr = 0 # nonspecific attraction range
        k_nonspec_atr = 0 # nonspcific attraction constant
        k_rep = 1 # repulsive attraction constant
        ps= IMP.npctransport.SitesPairScore(r_sites,k_sites,0.0,0.0,
                                            r_nonspec_atr, k_nonspec_atr, k_rep,
                                            s0, s1)
        IMP.set_log_level(IMP.SILENT)
        r= IMP.core.PairRestraint(m, ps, (rb0.get_particle_index(), rb1.get_particle_index()))
        sf = IMP.core.RestraintsScoringFunction([r])
        w= IMP.display.PymolWriter("out.pym")
        cg= IMP.core.ConjugateGradients(m)
        cg.set_scoring_function(sf)
        # Only the rigid body translations are optimized, and CG scales
        # each coordinate by its spread over all particles. With only two
        # particles, some starting orientations leave CG stuck with the
        # spheres just touching, before the sites meet; every call to
        # optimize() then gives up at the same point. This is a limitation
        # of the optimizer, not of the score, so try a new random starting
        # configuration if this happens.
        for attempt in range(5):
            w.set_frame(2 * attempt)
            self._randomize([rb0, rb1], [s0, s1], bb)
            self._show([rb0, rb1], [s0, s1], w)
            print("Initial score:",sf.evaluate(True))

            print("==\nRandomized rb0 and rb1:\n==")
            rb0.get_particle().show()
            rb1.get_particle().show()

            for i in range(10):
                cg.optimize(100)
            print("==\nOptimized rb0 and rb1:\n==")
            rb0.get_particle().show()
            rb1.get_particle().show()
            w.set_frame(2 * attempt + 1)
            self._show([rb0, rb1], [s0, s1], w)
            rf0= rb0.get_reference_frame()
            rf1= rb1.get_reference_frame()
            s0g= rf0.get_global_coordinates(s0[0].get_center())
            s1g= rf1.get_global_coordinates(s1[0].get_center())
            d= IMP.algebra.get_distance(s0g, s1g)
            print("Optimized Sites:", s0g, s1g, "distance:", d)
            if d < 0.1:
                break
        score= sf.evaluate(True)
        best_score_sites= -r_sites*k_sites
        print("Optimized score: ",score)
        self.assertLess(d, 0.1)
        # Score is exactly best_score_sites if the sites are within
        # SitesPairScore's minimum distance (and the spheres don't overlap)
        self.assertLess(score, 0.99*best_score_sites)
        self.assertGreaterEqual(score, best_score_sites)
if __name__ == '__main__':
    IMP.test.main()
