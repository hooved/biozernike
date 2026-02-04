package org.rcsb.biozernike;

import org.junit.jupiter.api.Test;
import org.rcsb.biozernike.descriptor.Descriptor;
import org.rcsb.biozernike.descriptor.DescriptorConfig;
import org.rcsb.biozernike.descriptor.DescriptorMode;
import org.rcsb.biozernike.volume.Volume;
import org.rcsb.biozernike.zernike.ZernikeMoments;

import javax.vecmath.Matrix3d;
import javax.vecmath.Point3d;
import java.util.EnumSet;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Tests for small molecule support using atomic elements (H, C_, N, O, etc.)
 */
public class SmallMoleculeTest {

    /**
     * Test that we can create a Volume from atomic coordinates with element names.
     * Uses a simple ethanol molecule: C2H5OH
     */
    @Test
    public void testEthanolVolume() {
        // Ethanol approximate coordinates (Angstroms)
        Point3d[] coords = new Point3d[] {
            new Point3d(0.0, 0.0, 0.0),      // C1 (methyl carbon)
            new Point3d(1.54, 0.0, 0.0),     // C2 (methylene carbon)
            new Point3d(2.34, 1.2, 0.0),     // O (hydroxyl oxygen)
            new Point3d(-0.5, 0.9, 0.3),     // H
            new Point3d(-0.5, -0.9, 0.3),    // H
            new Point3d(-0.5, 0.0, -1.0),    // H
            new Point3d(1.8, -0.5, 0.9),     // H
            new Point3d(1.8, -0.5, -0.9),    // H
            new Point3d(3.2, 1.0, 0.0),      // H (hydroxyl)
        };

        // Element names - using "C_" for carbon to avoid conflict with cytosine
        String[] elements = new String[] {
            "C_", "C_", "O", "H", "H", "H", "H", "H", "H"
        };

        Volume volume = new Volume();
        volume.create(coords, elements);

        assertFalse(volume.isEmpty(), "Volume should not be empty");
        assertTrue(volume.getVolumeMass() > 0, "Volume mass should be positive");

        // Compute Zernike moments
        ZernikeMoments zm = new ZernikeMoments(volume, 10);
        assertNotNull(zm.getOriginalMoments());

        System.out.println("Ethanol volume created successfully");
        System.out.println("Volume mass: " + volume.getVolumeMass());
        System.out.println("Radius of gyration: " + volume.getRadiusVarReal() + " Å");
    }

    /**
     * Test rotational invariance: the same molecule in different orientations
     * should produce similar fingerprints (norms of Zernike moments).
     *
     * Note: Very small molecules (< 5 atoms) have large voxelization artifacts.
     * We use benzene (12 atoms) for a more realistic test.
     */
    @Test
    public void testRotationalInvariance() {
        // Benzene C6H6 - 12 atoms, planar hexagonal
        double r = 1.4;
        Point3d[] benzeneCoords = new Point3d[12];
        String[] benzeneElements = new String[12];

        for (int i = 0; i < 6; i++) {
            double angle = i * Math.PI / 3;
            benzeneCoords[i] = new Point3d(r * Math.cos(angle), r * Math.sin(angle), 0);
            benzeneElements[i] = "C_";
        }
        double rH = 2.5;
        for (int i = 0; i < 6; i++) {
            double angle = i * Math.PI / 3;
            benzeneCoords[6 + i] = new Point3d(rH * Math.cos(angle), rH * Math.sin(angle), 0);
            benzeneElements[6 + i] = "H";
        }

        // Original orientation - use fingerprint (norms) which are more stable
        Volume vol1 = new Volume();
        vol1.create(benzeneCoords, benzeneElements);
        InvariantNorm norm1 = new InvariantNorm(vol1, 10);
        List<Double> fp1 = norm1.getFingerprint();

        // Rotate 45 degrees around z-axis
        Point3d[] rotated1 = rotatePoints(benzeneCoords, 0, 0, Math.PI / 4);
        Volume vol2 = new Volume();
        vol2.create(rotated1, benzeneElements);
        InvariantNorm norm2 = new InvariantNorm(vol2, 10);
        List<Double> fp2 = norm2.getFingerprint();

        // Rotate by arbitrary angles
        Point3d[] rotated2 = rotatePoints(benzeneCoords, 0.7, 1.2, 2.1);
        Volume vol3 = new Volume();
        vol3.create(rotated2, benzeneElements);
        InvariantNorm norm3 = new InvariantNorm(vol3, 10);
        List<Double> fp3 = norm3.getFingerprint();

        // Use cosine similarity - should be very close to 1.0
        double sim1 = cosineSimilarity(fp1, fp2);
        double sim2 = cosineSimilarity(fp1, fp3);

        System.out.println("Rotational invariance test for benzene:");
        System.out.println("Cosine similarity (45° z-rotation): " + sim1);
        System.out.println("Cosine similarity (arbitrary rotation): " + sim2);
        System.out.println("Fingerprint length: " + fp1.size());

        // Fingerprints should be nearly identical (> 99% similar)
        assertTrue(sim1 > 0.99, "Fingerprint too different after 45° rotation: " + sim1);
        assertTrue(sim2 > 0.99, "Fingerprint too different after arbitrary rotation: " + sim2);
    }

    /**
     * Test translational invariance: shifting the molecule should not change descriptors.
     */
    @Test
    public void testTranslationalInvariance() {
        // Methane molecule
        Point3d[] methaneCoords = new Point3d[] {
            new Point3d(0.0, 0.0, 0.0),       // C
            new Point3d(0.63, 0.63, 0.63),    // H
            new Point3d(-0.63, -0.63, 0.63),  // H
            new Point3d(-0.63, 0.63, -0.63),  // H
            new Point3d(0.63, -0.63, -0.63),  // H
        };
        String[] elements = new String[] {"C_", "H", "H", "H", "H"};

        // Original position
        Volume vol1 = new Volume();
        vol1.create(methaneCoords, elements);
        InvariantNorm norm1 = new InvariantNorm(vol1, 10);
        List<Double> invariants1 = norm1.getInvariants(2);

        // Translate by large offset
        Point3d[] translatedCoords = translatePoints(methaneCoords, 100.0, -50.0, 75.0);
        Volume vol2 = new Volume();
        vol2.create(translatedCoords, elements);
        InvariantNorm norm2 = new InvariantNorm(vol2, 10);
        List<Double> invariants2 = norm2.getInvariants(2);

        double tolerance = 1e-6;
        for (int i = 0; i < invariants1.size(); i++) {
            assertEquals(invariants1.get(i), invariants2.get(i), tolerance,
                "Invariant " + i + " differs after translation");
        }

        System.out.println("Translational invariance verified for methane molecule");
    }

    /**
     * Test that similar shapes produce similar descriptors.
     * Compare two tetrahedral molecules with different atom types.
     */
    @Test
    public void testShapeSimilarity() {
        // Tetrahedral geometry - methane (CH4)
        Point3d[] methaneCoords = new Point3d[] {
            new Point3d(0.0, 0.0, 0.0),       // C center
            new Point3d(0.63, 0.63, 0.63),    // H
            new Point3d(-0.63, -0.63, 0.63),  // H
            new Point3d(-0.63, 0.63, -0.63),  // H
            new Point3d(0.63, -0.63, -0.63),  // H
        };
        String[] methaneElements = new String[] {"C_", "H", "H", "H", "H"};

        // Same tetrahedral geometry but with nitrogen center - ammonia-like but with 4 H
        // (hypothetical NH4+ geometry)
        Point3d[] nh4Coords = new Point3d[] {
            new Point3d(0.0, 0.0, 0.0),       // N center
            new Point3d(0.63, 0.63, 0.63),    // H
            new Point3d(-0.63, -0.63, 0.63),  // H
            new Point3d(-0.63, 0.63, -0.63),  // H
            new Point3d(0.63, -0.63, -0.63),  // H
        };
        String[] nh4Elements = new String[] {"N", "H", "H", "H", "H"};

        Volume vol1 = new Volume();
        vol1.create(methaneCoords, methaneElements);
        InvariantNorm norm1 = new InvariantNorm(vol1, 10);
        List<Double> fingerprint1 = norm1.getFingerprint();

        Volume vol2 = new Volume();
        vol2.create(nh4Coords, nh4Elements);
        InvariantNorm norm2 = new InvariantNorm(vol2, 10);
        List<Double> fingerprint2 = norm2.getFingerprint();

        // Calculate cosine similarity between fingerprints
        double similarity = cosineSimilarity(fingerprint1, fingerprint2);

        System.out.println("CH4 vs NH4+ shape similarity (cosine): " + similarity);
        System.out.println("Fingerprint length: " + fingerprint1.size());

        // They should be quite similar since the geometry is identical
        // (only the central atom differs slightly in radius)
        assertTrue(similarity > 0.95, "Tetrahedral molecules should have similar shapes");
    }

    /**
     * Test with a more complex molecule - benzene ring.
     */
    @Test
    public void testBenzeneRing() {
        // Benzene C6H6 - planar hexagonal
        double r = 1.4; // C-C bond length
        Point3d[] benzeneCoords = new Point3d[12]; // 6 C + 6 H
        String[] benzeneElements = new String[12];

        // Carbon ring
        for (int i = 0; i < 6; i++) {
            double angle = i * Math.PI / 3;
            benzeneCoords[i] = new Point3d(r * Math.cos(angle), r * Math.sin(angle), 0);
            benzeneElements[i] = "C_";
        }

        // Hydrogen atoms (outer ring)
        double rH = 2.5;
        for (int i = 0; i < 6; i++) {
            double angle = i * Math.PI / 3;
            benzeneCoords[6 + i] = new Point3d(rH * Math.cos(angle), rH * Math.sin(angle), 0);
            benzeneElements[6 + i] = "H";
        }

        Volume volume = new Volume();
        volume.create(benzeneCoords, benzeneElements);

        assertFalse(volume.isEmpty());

        InvariantNorm norm = new InvariantNorm(volume, 15);
        List<Double> fingerprint = norm.getFingerprint();

        System.out.println("Benzene fingerprint computed successfully");
        System.out.println("Fingerprint length: " + fingerprint.size());
        System.out.println("First 5 values: " + fingerprint.get(0) + ", " + fingerprint.get(1) + ", "
            + fingerprint.get(2) + ", " + fingerprint.get(3) + ", " + fingerprint.get(4));
    }

    // Helper methods

    private Point3d[] rotatePoints(Point3d[] points, double rx, double ry, double rz) {
        Matrix3d rotX = new Matrix3d();
        rotX.rotX(rx);
        Matrix3d rotY = new Matrix3d();
        rotY.rotY(ry);
        Matrix3d rotZ = new Matrix3d();
        rotZ.rotZ(rz);

        Matrix3d rot = new Matrix3d();
        rot.mul(rotX, rotY);
        rot.mul(rotZ);

        Point3d[] result = new Point3d[points.length];
        for (int i = 0; i < points.length; i++) {
            result[i] = new Point3d(points[i]);
            rot.transform(result[i]);
        }
        return result;
    }

    private Point3d[] translatePoints(Point3d[] points, double dx, double dy, double dz) {
        Point3d[] result = new Point3d[points.length];
        for (int i = 0; i < points.length; i++) {
            result[i] = new Point3d(points[i].x + dx, points[i].y + dy, points[i].z + dz);
        }
        return result;
    }

    private double cosineSimilarity(List<Double> a, List<Double> b) {
        double dot = 0, normA = 0, normB = 0;
        for (int i = 0; i < a.size(); i++) {
            dot += a.get(i) * b.get(i);
            normA += a.get(i) * a.get(i);
            normB += b.get(i) * b.get(i);
        }
        return dot / (Math.sqrt(normA) * Math.sqrt(normB));
    }
}
