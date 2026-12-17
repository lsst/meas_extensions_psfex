# This file is part of meas_extensions_psfex.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import math
import numpy as np
import unittest

import lsst.utils.tests
import lsst.afw.image as afwImage
import lsst.afw.detection as afwDetection
import lsst.afw.geom as afwGeom
import lsst.geom as geom
import lsst.afw.math as afwMath
import lsst.afw.table as afwTable
import lsst.daf.base as dafBase
import lsst.meas.algorithms as measAlg
import lsst.afw.image.testUtils  # Inject some test helpers.
from lsst.meas.base import SingleFrameMeasurementTask
from lsst.meas.extensions.psfex import PsfexPsf
# register the PSF determiner
import lsst.meas.extensions.psfex.psfexPsfDeterminer
assert lsst.meas.extensions.psfex.psfexPsfDeterminer  # make pyflakes happy

try:
    display
except NameError:
    display = False
else:
    import lsst.afw.display as afwDisplay
    afwDisplay.setDefaultMaskTransparency(75)


def psfVal(ix, iy, x, y, sigma1, sigma2, b):
    """Return the value at (ix, iy) of a double Gaussian
       (N(0, sigma1^2) + b*N(0, sigma2^2))/(1 + b)
       centered at (x, y)
    """
    dx, dy = x - ix, y - iy
    theta = np.radians(30)
    ab = 1.0/0.75                       # axis ratio
    c, s = np.cos(theta), np.sin(theta)
    u, v = c*dx - s*dy, s*dx + c*dy

    return (math.exp(-0.5*(u**2 + (v*ab)**2)/sigma1**2)
            + b*math.exp(-0.5*(u**2 + (v*ab)**2)/sigma2**2))/(1 + b)


class SpatialModelPsfTestCase(lsst.utils.tests.TestCase):
    """A test case for SpatialModelPsf"""

    def measure(self, footprintSet, exposure):
        """Measure a set of Footprints, returning a SourceCatalog"""
        catalog = afwTable.SourceCatalog(self.schema)
        if display:
            afwDisplay.Display(frame=0).mtv(exposure, title="Original")

        footprintSet.makeSources(catalog)

        self.measureSources.run(catalog, exposure)
        return catalog

    def setUp(self):
        config = SingleFrameMeasurementTask.ConfigClass()
        config.slots.apFlux = 'base_CircularApertureFlux_12_0'
        self.schema = afwTable.SourceTable.makeMinimalSchema()

        self.measureSources = SingleFrameMeasurementTask(self.schema, config=config)

        width, height = 110, 301

        self.mi = afwImage.MaskedImageF(geom.ExtentI(width, height))
        self.mi.set(0)
        sd = 3                          # standard deviation of image
        self.mi.getVariance().set(sd*sd)
        self.mi.getMask().addMaskPlane("DETECTED")

        self.ksize = 31                      # size of desired kernel

        sigma1 = 1.75
        sigma2 = 2*sigma1

        self.exposure = afwImage.makeExposure(self.mi)
        self.exposure.setPsf(measAlg.DoubleGaussianPsf(self.ksize, self.ksize,
                                                       1.5*sigma1, 1, 0.1))
        cdMatrix = np.array([1.0, 0.0, 0.0, 1.0])
        cdMatrix.shape = (2, 2)
        wcs = afwGeom.makeSkyWcs(crpix=geom.PointD(0, 0),
                                 crval=geom.SpherePoint(0.0, 0.0, geom.degrees),
                                 cdMatrix=cdMatrix)
        self.exposure.setWcs(wcs)

        #
        # Make a kernel with the exactly correct basis functions.
        # Useful for debugging
        #
        basisKernelList = []
        for sigma in (sigma1, sigma2):
            basisKernel = afwMath.AnalyticKernel(self.ksize, self.ksize,
                                                 afwMath.GaussianFunction2D(sigma, sigma))
            basisImage = afwImage.ImageD(basisKernel.getDimensions())
            basisKernel.computeImage(basisImage, True)
            basisImage /= np.sum(basisImage.getArray())

            if sigma == sigma1:
                basisImage0 = basisImage
            else:
                basisImage -= basisImage0

            basisKernelList.append(afwMath.FixedKernel(basisImage))

        order = 1                                # 1 => up to linear
        spFunc = afwMath.PolynomialFunction2D(order)

        exactKernel = afwMath.LinearCombinationKernel(basisKernelList, spFunc)
        exactKernel.setSpatialParameters([[1.0, 0, 0],
                                          [0.0, 0.5*1e-2, 0.2e-2]])

        rand = afwMath.Random()               # make these tests repeatable by setting seed

        addNoise = True

        if addNoise:
            im = self.mi.getImage()
            afwMath.randomGaussianImage(im, rand)  # N(0, 1)
            im *= sd                              # N(0, sd^2)
            del im

        xarr, yarr = [], []

        # NOTE: Warning to those trying to add sources near the edges here:
        # self.subtractStars() assumes that every source is able to have the
        # psf subtracted. That's not possible for sources on the edge, so the
        # chi2 calculation that is asserted on will be off.
        for x, y in [(20, 20), (60, 20),
                     (30, 35),
                     (50, 50),
                     (20, 90), (70, 160), (25, 265), (75, 275), (85, 30),
                     (50, 120), (70, 80),
                     (60, 210), (20, 210),
                     ]:
            xarr.append(x)
            yarr.append(y)

        for x, y in zip(xarr, yarr):
            dx = rand.uniform() - 0.5   # random (centered) offsets
            dy = rand.uniform() - 0.5

            k = exactKernel.getSpatialFunction(1)(x, y)  # functional variation of Kernel ...
            b = (k*sigma1**2/((1 - k)*sigma2**2))       # ... converted double Gaussian's "b"

            # flux = 80000 - 20*x - 10*(y/float(height))**2
            flux = 80000*(1 + 0.1*(rand.uniform() - 0.5))
            I0 = flux*(1 + b)/(2*np.pi*(sigma1**2 + b*sigma2**2))
            for iy in range(y - self.ksize//2, y + self.ksize//2 + 1):
                if iy < 0 or iy >= self.mi.getHeight():
                    continue

                for ix in range(x - self.ksize//2, x + self.ksize//2 + 1):
                    if ix < 0 or ix >= self.mi.getWidth():
                        continue

                    II = I0*psfVal(ix, iy, x + dx, y + dy, sigma1, sigma2, b)
                    Isample = rand.poisson(II) if addNoise else II
                    self.mi.image[ix, iy, afwImage.LOCAL] += Isample
                    self.mi.variance[ix, iy, afwImage.LOCAL] += II

        bbox = geom.BoxI(geom.PointI(0, 0), geom.ExtentI(width, height))
        self.cellSet = afwMath.SpatialCellSet(bbox, 100)

        self.footprintSet = afwDetection.FootprintSet(self.mi, afwDetection.Threshold(100), "DETECTED")
        self.catalog = self.measure(self.footprintSet, self.exposure)

        for source in self.catalog:
            cand = measAlg.makePsfCandidate(source, self.exposure)
            self.cellSet.insertCandidate(cand)

    def tearDown(self):
        del self.cellSet
        del self.exposure
        del self.mi
        del self.footprintSet
        del self.catalog
        del self.schema
        del self.measureSources

    def setupDeterminer(self, exposure, fluxField=None):
        """Setup the starSelector and psfDeterminer"""
        starSelectorClass = measAlg.sourceSelectorRegistry["objectSize"]
        starSelectorConfig = starSelectorClass.ConfigClass()
        starSelectorConfig.sourceFluxField = "base_GaussianFlux_instFlux"
        starSelectorConfig.badFlags = ["base_PixelFlags_flag_edge",
                                       "base_PixelFlags_flag_interpolatedCenter",
                                       "base_PixelFlags_flag_saturatedCenter",
                                       "base_PixelFlags_flag_crCenter",
                                       ]
        starSelectorConfig.widthStdAllowed = 0.5  # Set to match when the tolerance of the test was set

        self.starSelector = starSelectorClass(config=starSelectorConfig)

        self.makePsfCandidates = measAlg.MakePsfCandidatesTask()

        psfDeterminerClass = measAlg.psfDeterminerRegistry["psfex"]
        psfDeterminerConfig = psfDeterminerClass.ConfigClass()
        width, height = exposure.getMaskedImage().getDimensions()
        psfDeterminerConfig.sizeCellX = width
        psfDeterminerConfig.sizeCellY = height//3
        psfDeterminerConfig.spatialOrder = 1
        if fluxField is not None:
            psfDeterminerConfig.photometricFluxField = fluxField

        self.psfDeterminer = psfDeterminerClass(psfDeterminerConfig)

    def subtractStars(self, exposure, catalog, chi_lim=-1):
        """Subtract the exposure's PSF from all the sources in catalog"""
        mi, psf = exposure.getMaskedImage(), exposure.getPsf()

        subtracted = mi.Factory(mi, True)
        for s in catalog:
            xc, yc = s.getX(), s.getY()
            bbox = subtracted.getBBox(afwImage.PARENT)
            if bbox.contains(geom.PointI(int(xc), int(yc))):
                measAlg.subtractPsf(psf, subtracted, xc, yc)
        chi = subtracted.Factory(subtracted, True)
        var = subtracted.getVariance()
        np.sqrt(var.getArray(), var.getArray())  # inplace sqrt
        chi /= var

        if display:
            afwDisplay.Display(frame=1).mtv(subtracted, title="Subtracted")
            afwDisplay.Display(frame=2).mtv(chi, title="Chi")
            xc, yc = exposure.getWidth()//2, exposure.getHeight()//2
            afwDisplay.Display(frame=3).mtv(psf.computeImage(geom.Point2D(xc, yc)),
                                            title="Psf %.1f,%.1f" % (xc, yc))

        chi_min, chi_max = np.min(chi.getImage().getArray()), np.max(chi.getImage().getArray())

        if chi_lim > 0:
            self.assertGreater(chi_min, -chi_lim)
            self.assertLess(chi_max, chi_lim)

    def testPsfexDeterminer(self):
        """Test the (Psfex) psfDeterminer on subImages"""

        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates
        psf, _ = self.psfDeterminer.determinePsf(self.exposure, psfCandidateList, metadata)
        self.exposure.setPsf(psf)

        # Test how well we can subtract the PSF model
        self.subtractStars(self.exposure, self.catalog, chi_lim=5.6)

        # Test PsfexPsf.computeBBox
        pos = psf.getAveragePosition()
        self.assertEqual(psf.computeBBox(pos), psf.computeKernelImage(pos).getBBox())
        self.assertEqual(psf.computeBBox(pos), psf.getKernel(pos).getBBox())

        for position in (geom.Point2D(50.5, 150.5), geom.Point2D(-50.8, -150.8)):
            with self.subTest(position=position):
                image = psf.computeImage(position)
                self.assertEqual(image.getBBox(), psf.computeImageBBox(position))
                self.assertEqual(
                    image.getBBox(),
                    geom.Box2I.makeCenteredBox(position, image.getBBox().getDimensions()),
                )
                array = image.getArray()
                box = image.getBBox()
                xx = np.arange(box.getMinX(), box.getMaxX() + 1)
                yy = np.arange(box.getMinY(), box.getMaxY() + 1)
                total = array.sum()
                self.assertFloatsAlmostEqual(
                    array.sum(axis=0) @ xx / total, position.getX(), atol=0.1
                )
                self.assertFloatsAlmostEqual(
                    array.sum(axis=1) @ yy / total, position.getY(), atol=0.1
                )

    def testPsfexDeterminerTooFewGoodStars(self):
        """Test the (Psfex) psfDeterminer with too few good stars."""
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates

        psfCandidateListShort = psfCandidateList[0: 3]

        with self.assertRaisesRegex(
            lsst.meas.extensions.psfex.psfexPsfDeterminer.PsfexTooFewGoodStarsError,
            "Failed to determine psfex psf: too few good stars"
        ):
            self.psfDeterminer.determinePsf(self.exposure, psfCandidateListShort, metadata)

    def testPsfexDeterminerNoStars(self):
        """Test the (Psfex) psfDeterminer with no stars at all."""
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()
        psfCandidateListEmpty = []

        with self.assertRaisesRegex(
            lsst.meas.extensions.psfex.psfexPsfDeterminer.PsfexNoStarsError, "No psf candidates supplied."
        ):
            self.psfDeterminer.determinePsf(self.exposure, psfCandidateListEmpty, metadata)

    def testPsfexDeterminerNoGoodStars(self):
        """Test the (Psfex) psfDeterminer with no good stars."""
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates

        # Get the first three stars to make them bad in various ways.
        psfCandidateListNoGoodStars = psfCandidateList[0: 3]

        # For the first star, make the centroid bad.
        s1 = psfCandidateListNoGoodStars[0].getSource()
        s1["base_SdssCentroid_x"] = np.nan

        # For the second star, make the default flux flagged.
        s2 = psfCandidateListNoGoodStars[1].getSource()
        s2.set("base_CircularApertureFlux_9_0_flag", True)

        # For the third star, make the default flux negative.
        s3 = psfCandidateListNoGoodStars[2].getSource()
        s3.set("base_CircularApertureFlux_9_0_instFlux", -0.25)

        with self.assertRaisesRegex(
            lsst.meas.extensions.psfex.psfexPsfDeterminer.PsfexNoGoodStarsError,
            "No good psf candidates to pass to psfex out of 3 available.",
        ):
            self.psfDeterminer.determinePsf(self.exposure, psfCandidateListNoGoodStars, metadata)

    def testPsfDeterminerChangeFluxField(self):
        """Test the psfDeterminer with a different flux normalization field."""
        # We test here with an aperture that we would be unlikely to ever use
        # as a default.
        self.setupDeterminer(self.exposure, fluxField="base_CircularApertureFlux_6_0_instFlux")
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates
        psf, _ = self.psfDeterminer.determinePsf(self.exposure, psfCandidateList, metadata)
        self.exposure.setPsf(psf)

        # Test how well we can subtract the PSF model
        self.subtractStars(self.exposure, self.catalog, chi_lim=5.6)

    def testPsfDeterminerDownsample(self):
        """Test the psfDeterminer with downsampling."""
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        # Decrease the maximum number of stars.
        # Without more changes to the test harness, we do not have access to
        # which psf stars were used. With only 3 stars we fail below so we use
        # this to confirm that the selection code is triggering.
        self.psfDeterminer.config.maxCandidates = 10

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates
        self.psfDeterminer.determinePsf(self.exposure, psfCandidateList, metadata)

        self.assertEqual(metadata['numAvailStars'], self.psfDeterminer.config.maxCandidates)
        self.assertLessEqual(metadata['numGoodStars'], self.psfDeterminer.config.maxCandidates)

    def testSerializationData(self):
        """Test that we can round-trip through the new PsfExSerializationData
        struct.
        """
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates
        psf1, _ = self.psfDeterminer.determinePsf(self.exposure, psfCandidateList, metadata)

        data = psf1.getSerializationData()
        psf2 = PsfexPsf.fromSerializationData(data)
        self.assertEqual(psf1.getAveragePosition(), psf2.getAveragePosition())
        self.assertImagesEqual(psf1.computeImage(psf1.getAveragePosition()),
                               psf2.computeImage(psf2.getAveragePosition()))

    def testBadNormalizationRaises(self):
        """Test that evaluating a model that's non-finite or negative before
        normalization raises an exception.
        """
        self.setupDeterminer(self.exposure)
        metadata = dafBase.PropertyList()

        stars = self.starSelector.run(self.catalog, exposure=self.exposure)
        psfCandidateList = self.makePsfCandidates.run(stars.sourceCat, exposure=self.exposure).psfCandidates
        psf1, _ = self.psfDeterminer.determinePsf(self.exposure, psfCandidateList, metadata)
        # Modifying the serialization data is a somewhat artificial but very
        # effective way of forcing a bad pre-normalization.  It' not clear how
        # much these states could actually occur outside of tests, but it's
        # better to be defensive.
        for corruption in ("compNaN", "compZero", "contextScaleZero", "compAllNegative"):
            with self.subTest(corruption):
                data = psf1.getSerializationData()
                if corruption == "compNaN":
                    data.comp[0] = np.nan
                elif corruption == "compZero":
                    data.comp[:] = 0.0
                elif corruption == "contextScaleZero":
                    data.context[0][1] = 0.0
                else:
                    # A strictly-negative model would normalize back to total
                    # flux 1; only the pre-normalization sum is bad.
                    data.comp[:] = -np.abs(data.comp[:]) - 1e-6
                psf2 = PsfexPsf.fromSerializationData(data)
                position = psf2.getAveragePosition()
                with self.assertRaises(afwDetection.InvalidPsfError):
                    psf2.computeKernelImage(position)
                with self.assertRaises(afwDetection.InvalidPsfError):
                    psf2.computeImage(position)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
