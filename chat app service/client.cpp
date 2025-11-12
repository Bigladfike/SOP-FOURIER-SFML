#include <winsock2.h>
#include <ws2tcpip.h>
#include <iostream>
#pragma comment(lib, "ws2_32.lib")

int main2() {
    WSADATA wsa;
    if (WSAStartup(MAKEWORD(2, 2), &wsa) != 0) {
        std::cerr << "Failed to init Winsock\n";
        return 1;
    }

    SOCKET clientfd = socket(AF_INET, SOCK_STREAM, 0);
    if (clientfd == INVALID_SOCKET) {
        std::cerr << "Socket creation failed\n";
        WSACleanup();
        return 1;
    }

    sockaddr_in serverAddr{};
    serverAddr.sin_family = AF_INET;
    serverAddr.sin_port = htons(8080);

    // Connect to localhost
    if (inet_pton(AF_INET, "127.0.0.1", &serverAddr.sin_addr) <= 0) {
        std::cerr << "Invalid address\n";
        closesocket(clientfd);
        WSACleanup();
        return 1;
    }

    if (connect(clientfd, (struct sockaddr*)&serverAddr, sizeof(serverAddr)) == SOCKET_ERROR) {
        std::cerr << "Connection failed\n";
        closesocket(clientfd);
        WSACleanup();
        return 1;
    }

    const char* message = "hej jacob";
    send(clientfd, message, strlen(message), 0);

    closesocket(clientfd);
    WSACleanup();
    return 0;
}
