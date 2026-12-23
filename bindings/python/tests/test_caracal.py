import unittest
import caracal


class TestCaracal(unittest.TestCase):
    def test_markers(self):
        for profile in range(5):
            pixels = 240 if profile == 2 else 275
            reader = caracal.Detector(pixels, pixels, profile)
            camera = reader.config.camera
            camera.fx = camera.fy = 600
            camera.cx = camera.cy = (pixels-1)/2
            image = caracal.render(profile, 195, pixels)
            for data in (memoryview(image), bytes(image)):
                result = reader.detect(data)
                self.assertEqual([d.id for d in result], [195])
                self.assertTrue(result[0].pose_valid)
                self.assertTrue(result[0].covariance_valid)
                self.assertGreaterEqual(result[0].pose_ambiguity, 1)
                self.assertGreaterEqual(len(reader.points(data, result[0])), 4)

    def test_bad_frame(self):
        with self.assertRaises(ValueError):
            caracal.Detector(80, 80).detect(bytearray(6399))

    def test_geometry(self):
        from math import sin, cos
        g = caracal.Geometry(12)
        left, right, robot, board = [], [], [], []
        for i in range(9):
            a, b = .38*cos(i), .4*sin(.7*i)
            r = [cos(a), sin(a)*sin(b), sin(a)*cos(b),
                 0, cos(b), -sin(b), -sin(a), cos(a)*sin(b), cos(a)*cos(b)]
            t = [.06*sin(i), .04*cos(i), .5+.03*cos(i)]
            board.append(caracal.Transform(tuple(r), tuple(t)))
            inv = [r[k+3*j] for k in range(3) for j in range(3)]
            robot.append(caracal.Transform(tuple(inv), tuple(
                -sum(t[k]*inv[3*j+k] for k in range(3)) for j in range(3))))
            for views, baseline in ((left, 0), (right, .065)):
                frame = []
                for j in range(25):
                    x, y = .035*(j%5-2), .035*(j//5-2)
                    u, v, z = (t[k]+r[k*3]*x+r[k*3+1]*y for k in range(3))
                    frame.append(caracal.Point(x, y, 319.5+540*(u-baseline)/z, 239.5+545*v/z))
                views.append(frame)
        k, poses = g.calibrate(caracal.PINHOLE, 640, 480, left)
        self.assertAlmostEqual(k.camera.fx, 540, places=4)
        self.assertEqual(poses[0].inliers, 25)
        self.assertTrue(g.estimate_pose(k.camera, left[0]).covariance_valid)
        identity = caracal.Transform((1,0,0,0,1,0,0,0,1), (0,0,0))
        result = g.localize_rig(k.camera, [(45, caracal.GRID, .16, identity, left[0])])
        self.assertEqual(result.matched_markers, 1)
        stereo, poses = g.calibrate_stereo(k.camera, k.camera, left, right)
        self.assertAlmostEqual(stereo.baseline_m, .065, places=6)
        self.assertAlmostEqual(poses[1].pose.translation[2], board[1].translation[2], places=5)
        hand = g.calibrate_hand_eye(caracal.EYE_IN_HAND, robot, board)
        self.assertAlmostEqual(hand.transform.rotation[0], 1, places=6)
        with self.assertRaises(ValueError):
            g.calibrate_stereo(k.camera, k.camera, left, right[:-1])
        with self.assertRaises(ValueError):
            g.calibrate(caracal.PINHOLE, 640, 480, left[:2])
