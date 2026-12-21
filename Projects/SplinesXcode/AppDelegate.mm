
#import "AppDelegate.h"
#import "AppView.h"


@interface AppDelegate ()
@property (strong) IBOutlet NSWindow *window;
@end


@implementation AppDelegate

- (void)applicationDidFinishLaunching:(NSNotification *)aNotification {
    self.window.contentView = [[AppView alloc]
        initWithFrame:self.window.contentView.bounds];
}


- (void)applicationWillTerminate:(NSNotification *)aNotification {
}


- (BOOL)applicationShouldTerminateAfterLastWindowClosed:(NSApplication *)app {
    return YES;
}


- (BOOL)applicationSupportsSecureRestorableState:(NSApplication *)app {
    return YES;
}


@end
