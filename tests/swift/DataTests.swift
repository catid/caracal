import Caracal
import XCTest

final class DataTests: XCTestCase {
    func testDataRoundTrip() {
        var config = caracal_data_config_t()
        caracal_data_config_init(&config)
        config.marker.side_m = 0.12
        config.camera.fx = 880
        config.camera.fy = 880
        config.camera.cx = 129.5
        config.camera.cy = 129.5

        let payload = [UInt8](0..<16)
        var pixels = [UInt8](repeating: 0, count: 260 * 260)
        let size = pixels.count
        XCTAssertEqual(caracal_data_render_gray(&config.marker, payload, payload.count,
                                                 260, &pixels, 260, size), CARACAL_OK)

        let bytes = caracal_data_workspace_size(260, 260)
        var scratch = [UInt8](repeating: 0, count: bytes)
        var hit = caracal_data_detection_t()
        caracal_data_detection_init(&hit)
        var count: Int32 = 0
        pixels.withUnsafeBufferPointer { buffer in
            var image = caracal_image_t()
            image.width = 260
            image.height = 260
            image.stride_bytes = 260
            image.data = buffer.baseAddress
            scratch.withUnsafeMutableBytes { arena in
                let ws = caracal_workspace_t(data: arena.baseAddress, bytes: bytes)
                XCTAssertEqual(caracal_data_detect(&config, ws, &image, &hit, &count), CARACAL_OK)
            }
        }
        XCTAssertEqual(count, 1)
        XCTAssertEqual(hit.payload_bytes, 16)
        XCTAssertEqual(withUnsafeBytes(of: hit.payload) { Array($0.prefix(16)) }, payload)
        XCTAssertEqual(hit.pose.pose.translation.2, 0.48, accuracy: 0.002)
    }
}
