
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


- (BOOL)applicationSupportsSecureRestorableState:(NSApplication *)app {
    return YES;
}


@end
