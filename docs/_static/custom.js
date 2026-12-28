// Custom JavaScript for siRNAforge documentation

document.addEventListener('DOMContentLoaded', function() {
    // Enhanced search functionality
    function enhanceSearch() {
        var searchInput = document.querySelector('input[type="search"]');
        if (searchInput) {
            searchInput.setAttribute('placeholder', '🔍 Search siRNAforge docs...');
        }
    }

    // Call enhancements
    enhanceSearch();

    // Add scroll-to-top functionality
    var scrollButton = document.createElement('button');
    scrollButton.innerHTML = '↑';
    scrollButton.className = 'scroll-to-top';
    scrollButton.style.cssText = `
        position: fixed;
        bottom: 20px;
        right: 20px;
        background: #2980b9;
        color: white;
        border: none;
        border-radius: 50%;
        width: 50px;
        height: 50px;
        cursor: pointer;
        display: none;
        z-index: 1000;
        font-size: 18px;
        box-shadow: 0 2px 5px rgba(0,0,0,0.2);
    `;

    scrollButton.addEventListener('click', function() {
        window.scrollTo({top: 0, behavior: 'smooth'});
    });

    document.body.appendChild(scrollButton);

    // Show/hide scroll button
    window.addEventListener('scroll', function() {
        if (window.pageYOffset > 300) {
            scrollButton.style.display = 'block';
        } else {
            scrollButton.style.display = 'none';
        }
    });
});
